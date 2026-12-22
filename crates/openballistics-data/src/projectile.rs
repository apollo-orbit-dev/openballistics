// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The projectiles, their physical characteristics and the numbers the
//! reports print for the dependence of drag and overturning moment on yaw.

use alloc::vec::Vec;

use openballistics::stability::{CoefficientTable, SpinProperties, Twist};
use openballistics::uncertainty::CoefficientUncertainty;
use openballistics::units::{Angle, Length, Mass, MomentOfInertia};

use crate::borrow::{self, BorrowedCoefficients, OwnProjectile};
use crate::error::Error;
use crate::node::{self, Coefficient, CoefficientNode, RepeatShotScatter, YawReduction};
use crate::round::{Note, Printed, Round, TracerDragRound, power_of_ten};
use crate::shape::ExternalShape;
use crate::source::{self, Source};
use crate::tables::{PhysicalRow, RawNote, SketchRow, brl_mr_3476, brl_mr_3733, brl_mr_3810};

/// A projectile whose spark-range measurements are in this crate.
///
/// The names are those the reports print, used as plain identification of
/// what was fired.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
#[non_exhaustive]
pub enum ReferenceProjectile {
    /// 7.62 mm M118 Match (Special Ball) bullet (BRL-MR-3733).
    M118Match,
    /// 7.62 mm 190 Grain Sierra Matchking bullet (BRL-MR-3733).
    Sierra190Matchking,
    /// 7.62 mm 168 Grain Sierra International bullet (BRL-MR-3733).
    Sierra168International,
    /// Caliber .50 Ball, M33 (BRL-MR-3810).
    BallM33,
    /// Caliber .50 API, M8 (BRL-MR-3810).
    ApiM8,
    /// Caliber .50 APIT, M20 with the tracer burnt out (BRL-MR-3810): the
    /// rounds of the spark-range tables.
    ApitM20BurntTracer,
    /// Caliber .50 APIT, M20 with a live tracer (BRL-MR-3810): physical
    /// characteristics and tracer-on drag measurements only.
    ApitM20LiveTracer,
    /// 5.56 mm Ball, SS-109 (BRL-MR-3476).
    BallSs109,
    /// 5.56 mm Ball, M855 (BRL-MR-3476).
    BallM855,
    /// 5.56 mm Tracer, L110 (BRL-MR-3476).
    TracerL110,
    /// 5.56 mm Tracer, M856 (BRL-MR-3476).
    TracerM856,
}

static M118_ROUNDS: [Round; 11] = Round::join(
    ReferenceProjectile::M118Match,
    &brl_mr_3733::TABLE_2,
    &brl_mr_3733::TABLE_5,
    0,
);
static SIERRA_190_ROUNDS: [Round; 12] = Round::join(
    ReferenceProjectile::Sierra190Matchking,
    &brl_mr_3733::TABLE_3,
    &brl_mr_3733::TABLE_6,
    0,
);
static SIERRA_168_ROUNDS: [Round; 16] = Round::join(
    ReferenceProjectile::Sierra168International,
    &brl_mr_3733::TABLE_4,
    &brl_mr_3733::TABLE_7,
    0,
);
static M33_ROUNDS: [Round; 16] = Round::join(
    ReferenceProjectile::BallM33,
    &brl_mr_3810::TABLE_2,
    &brl_mr_3810::TABLE_5,
    0,
);
static M8_ROUNDS: [Round; 24] = Round::join(
    ReferenceProjectile::ApiM8,
    &brl_mr_3810::TABLE_3,
    &brl_mr_3810::TABLE_6,
    0,
);
static M20_ROUNDS: [Round; 12] = Round::join(
    ReferenceProjectile::ApitM20BurntTracer,
    &brl_mr_3810::TABLE_4,
    &brl_mr_3810::TABLE_7,
    0,
);
static M20_TRACER_ROUNDS: [TracerDragRound; 14] =
    TracerDragRound::from_table(&brl_mr_3810::TABLE_8);
// BRL-MR-3476 prints two projectiles in each table, the type on the first
// row of each group. The row ranges of the groups come from the tables
// themselves; the lengths of the arrays are checked against them when the
// crate is compiled.
const SS109_ROWS: (&str, usize, usize) = same_rows(
    brl_mr_3476::TABLE_3_GROUPS[0],
    brl_mr_3476::TABLE_5_GROUPS[0],
);
const M855_ROWS: (&str, usize, usize) = same_rows(
    brl_mr_3476::TABLE_3_GROUPS[1],
    brl_mr_3476::TABLE_5_GROUPS[1],
);
const L110_ROWS: (&str, usize, usize) = same_rows(
    brl_mr_3476::TABLE_4_GROUPS[0],
    brl_mr_3476::TABLE_6_GROUPS[0],
);
const M856_ROWS: (&str, usize, usize) = same_rows(
    brl_mr_3476::TABLE_4_GROUPS[1],
    brl_mr_3476::TABLE_6_GROUPS[1],
);

/// The group of rows of a table of aerodynamic coefficients, checked when
/// the crate is compiled to be the same rows as the group of the table of
/// flight motion parameters.
///
/// The `assert!` is a compile-time check of the embedded tables: every
/// call of this function is the initializer of a `const` (the four
/// `*_ROWS` constants above), and the function is private, so it never
/// runs, and cannot panic, in a caller's program.
const fn same_rows(
    aero: (&'static str, usize, usize),
    motion: (&'static str, usize, usize),
) -> (&'static str, usize, usize) {
    assert!(aero.1 == motion.1 && aero.2 == motion.2);
    aero
}

static SS109_ROUNDS: [Round; 12] = Round::join(
    ReferenceProjectile::BallSs109,
    &brl_mr_3476::TABLE_3,
    &brl_mr_3476::TABLE_5,
    SS109_ROWS.1,
);
static M855_ROUNDS: [Round; 7] = Round::join(
    ReferenceProjectile::BallM855,
    &brl_mr_3476::TABLE_3,
    &brl_mr_3476::TABLE_5,
    M855_ROWS.1,
);
static L110_ROUNDS: [Round; 7] = Round::join(
    ReferenceProjectile::TracerL110,
    &brl_mr_3476::TABLE_4,
    &brl_mr_3476::TABLE_6,
    L110_ROWS.1,
);
static M856_ROUNDS: [Round; 9] = Round::join(
    ReferenceProjectile::TracerM856,
    &brl_mr_3476::TABLE_4,
    &brl_mr_3476::TABLE_6,
    M856_ROWS.1,
);
// Compile-time checks of the embedded tables (a `const` item is evaluated
// by the compiler only).
const _: () = {
    assert!(SS109_ROWS.2 - SS109_ROWS.1 == SS109_ROUNDS.len());
    assert!(M855_ROWS.2 - M855_ROWS.1 == M855_ROUNDS.len());
    assert!(L110_ROWS.2 - L110_ROWS.1 == L110_ROUNDS.len());
    assert!(M856_ROWS.2 - M856_ROWS.1 == M856_ROUNDS.len());
};

/// Everything the crate holds for one projectile.
struct Entry {
    name: &'static str,
    source: &'static Source,
    physical: &'static PhysicalRow,
    rounds: &'static [Round],
    tracer_drag_rounds: &'static [TracerDragRound],
    notes: &'static [RawNote],
}

impl ReferenceProjectile {
    /// Every projectile of the crate, grouped by report.
    #[must_use]
    pub fn all() -> &'static [ReferenceProjectile] {
        &[
            Self::M118Match,
            Self::Sierra190Matchking,
            Self::Sierra168International,
            Self::BallM33,
            Self::ApiM8,
            Self::ApitM20BurntTracer,
            Self::ApitM20LiveTracer,
            Self::BallSs109,
            Self::BallM855,
            Self::TracerL110,
            Self::TracerM856,
        ]
    }

    fn entry(self) -> Entry {
        let [m118, sierra_190, sierra_168] = &brl_mr_3733::TABLE_1;
        let [m33, m8, m20_live, m20_burnt] = &brl_mr_3810::TABLE_1;
        let [ss109, m855, l110, m856] = &brl_mr_3476::TABLE_1;
        let (name, source, physical, rounds, tracer_drag_rounds, notes): (
            &'static str,
            &'static Source,
            &'static PhysicalRow,
            &'static [Round],
            &'static [TracerDragRound],
            &'static [RawNote],
        ) = match self {
            Self::M118Match => (
                "M118 Match",
                &source::BRL_MR_3733,
                m118,
                &M118_ROUNDS,
                &[],
                &brl_mr_3733::NOTES,
            ),
            Self::Sierra190Matchking => (
                "190 Grain Sierra Matchking",
                &source::BRL_MR_3733,
                sierra_190,
                &SIERRA_190_ROUNDS,
                &[],
                &brl_mr_3733::NOTES,
            ),
            Self::Sierra168International => (
                "168 Grain Sierra International",
                &source::BRL_MR_3733,
                sierra_168,
                &SIERRA_168_ROUNDS,
                &[],
                &brl_mr_3733::NOTES,
            ),
            Self::BallM33 => (
                "Ball, M33",
                &source::BRL_MR_3810,
                m33,
                &M33_ROUNDS,
                &[],
                &brl_mr_3810::NOTES,
            ),
            Self::ApiM8 => (
                "API, M8",
                &source::BRL_MR_3810,
                m8,
                &M8_ROUNDS,
                &[],
                &brl_mr_3810::NOTES,
            ),
            Self::ApitM20BurntTracer => (
                "APIT, M20 (Burnt Tracer)",
                &source::BRL_MR_3810,
                m20_burnt,
                &M20_ROUNDS,
                &[],
                &brl_mr_3810::NOTES,
            ),
            Self::ApitM20LiveTracer => (
                "APIT, M20 (Live Tracer)",
                &source::BRL_MR_3810,
                m20_live,
                &[],
                &M20_TRACER_ROUNDS,
                &brl_mr_3810::NOTES,
            ),
            Self::BallSs109 => (
                "Ball, SS-109",
                &source::BRL_MR_3476,
                ss109,
                &SS109_ROUNDS,
                &[],
                &brl_mr_3476::NOTES,
            ),
            Self::BallM855 => (
                "Ball, M855",
                &source::BRL_MR_3476,
                m855,
                &M855_ROUNDS,
                &[],
                &brl_mr_3476::NOTES,
            ),
            Self::TracerL110 => (
                "Tracer, L110",
                &source::BRL_MR_3476,
                l110,
                &L110_ROUNDS,
                &[],
                &brl_mr_3476::NOTES,
            ),
            Self::TracerM856 => (
                "Tracer, M856",
                &source::BRL_MR_3476,
                m856,
                &M856_ROUNDS,
                &[],
                &brl_mr_3476::NOTES,
            ),
        };
        Entry {
            name,
            source,
            physical,
            rounds,
            tracer_drag_rounds,
            notes,
        }
    }

    /// The name of the projectile as its report prints it: the name of the
    /// table of physical characteristics for the caliber .50 and 5.56 mm
    /// projectiles (for example `Ball, M33`), and of the titles of the
    /// tables of aerodynamic characteristics for the 7.62 mm bullets (for
    /// example `168 Grain Sierra International`).
    #[must_use]
    pub fn name(&self) -> &'static str {
        self.entry().name
    }

    /// The report the data of this projectile are taken from.
    #[must_use]
    pub fn source(&self) -> Source {
        *self.entry().source
    }

    /// The measured physical characteristics: Table 1 of the report.
    #[must_use]
    pub fn physical_characteristics(&self) -> PhysicalCharacteristics {
        let entry = self.entry();
        let [diameter, mass, center_of_gravity, axial, transverse] =
            entry.physical.cells.map(Printed::new);
        PhysicalCharacteristics {
            table_name: entry.physical.name,
            diameter,
            mass,
            center_of_gravity,
            axial,
            transverse,
        }
    }

    /// The row of the report's sketches that shows this projectile.
    fn sketch(self) -> &'static SketchRow {
        let [m118, sierra_190, sierra_168] = &brl_mr_3733::SKETCHES;
        let [caliber_50] = &brl_mr_3810::SKETCHES;
        let [ss109, m855, l110, m856] = &brl_mr_3476::SKETCHES;
        match self {
            Self::M118Match => m118,
            Self::Sierra190Matchking => sierra_190,
            Self::Sierra168International => sierra_168,
            Self::BallM33 | Self::ApiM8 | Self::ApitM20BurntTracer | Self::ApitM20LiveTracer => {
                caliber_50
            }
            Self::BallSs109 => ss109,
            Self::BallM855 => m855,
            Self::TracerL110 => l110,
            Self::TracerM856 => m856,
        }
    }

    /// The dimensions of the exterior that the report's dimensioned sketch
    /// gives, in calibres: BRL-MR-3733 Figures 3 to 5 (pp. 11–13),
    /// BRL-MR-3810 Figure 4 (p. 11, one sketch for all of its projectiles)
    /// and BRL-MR-3476 Figures 2 and 3 (pp. 20–21). See [`ExternalShape`]
    /// for what the numbers are and what they leave out.
    ///
    /// **Experimental.**
    #[must_use]
    pub fn external_shape(&self) -> ExternalShape {
        ExternalShape::from_row(self.sketch())
    }

    /// The rounds of the spark-range firings, in the printed order of the
    /// report's tables (falling Mach number; in BRL-MR-3476 the three
    /// rounds of an earlier firing follow the others). Empty for
    /// [`ApitM20LiveTracer`](Self::ApitM20LiveTracer).
    ///
    /// Tables: BRL-MR-3733 Tables 2–7, pp. 52–57; BRL-MR-3810 Tables 2–7,
    /// pp. 56–61; BRL-MR-3476 Tables 3–6, pp. 50–53.
    #[must_use]
    pub fn rounds(&self) -> &'static [Round] {
        self.entry().rounds
    }

    /// The tracer-on drag measurements of BRL-MR-3810, Table 8, p. 62, for
    /// [`ApitM20LiveTracer`](Self::ApitM20LiveTracer); empty for every
    /// other projectile.
    #[must_use]
    pub fn tracer_drag_rounds(&self) -> &'static [TracerDragRound] {
        self.entry().tracer_drag_rounds
    }

    pub(crate) fn raw_notes(self) -> impl Iterator<Item = &'static RawNote> {
        let entry = self.entry();
        let table_name = entry.physical.name;
        entry
            .notes
            .iter()
            .filter(move |note| note.projectile.is_empty() || note.projectile == table_name)
    }

    /// The remarks on the tables of this projectile: digits that are
    /// damaged in the scanned report and how they were read, cells given
    /// as illegible, and oddities of the printed tables that are kept as
    /// printed.
    #[must_use]
    pub fn notes(&self) -> Vec<Note> {
        self.raw_notes().map(Note::from_raw).collect()
    }

    /// The quadratic yaw drag coefficient C_Dδ² of
    /// C_D = C_D0 + C_Dδ² δ² + … that BRL-MR-3476 quotes (pp. 12–13): 7.0
    /// "at supersonic speeds" and 9.8 "at subsonic speeds" for the SS-109
    /// and the M855; 5.7 and 6.4 for the L110 and the M856. The report
    /// prints no Mach number limits for the two regimes; none of its
    /// rounds lies between Mach 0.86 and 1.07.
    ///
    /// These are the numbers the report used to correct its drag data to
    /// zero yaw. This crate does not apply them: the report says that δ²
    /// is "the total angle of attack squared" but not which measure of a
    /// flight's yaw it used for it, so [`Round::drag`] stays the value at
    /// the round's yaw.
    ///
    /// `None` for the projectiles of the other two reports, which give the
    /// yaw drag coefficient as a plotted curve only.
    #[must_use]
    pub fn yaw_drag_coefficient(&self) -> Option<BySpeedRegime> {
        match self {
            Self::BallSs109 | Self::BallM855 => Some(BySpeedRegime::new(7.0, 9.8)),
            Self::TracerL110 | Self::TracerM856 => Some(BySpeedRegime::new(5.7, 6.4)),
            _ => None,
        }
    }

    /// The cubic coefficient C_2 of the overturning moment,
    /// C_Mα = C_Mα0 + C_2 δ² + … (BRL-MR-3733 Eq. (2), p. 3), as printed
    /// on Figures 24–26 of BRL-MR-3733 (pp. 32–34): M118 −5.0, 190 Grain
    /// Sierra Matchking −5.6 and 168 Grain Sierra International −4.4 for
    /// Mach numbers above 1; −4.3 for all three below 1. The figures give
    /// the regimes as M∞ > 1 and M∞ < 1 and nothing for Mach 1.
    ///
    /// `None` for the projectiles of the other reports: BRL-MR-3810 gives
    /// C_2 as a plotted curve only, and BRL-MR-3476 found no significant
    /// dependence of C_Mα on yaw.
    #[must_use]
    pub fn overturning_moment_cubic_coefficient(&self) -> Option<BySpeedRegime> {
        match self {
            Self::M118Match => Some(BySpeedRegime::new(-5.0, -4.3)),
            Self::Sierra190Matchking => Some(BySpeedRegime::new(-5.6, -4.3)),
            Self::Sierra168International => Some(BySpeedRegime::new(-4.4, -4.3)),
            _ => None,
        }
    }

    /// How the rounds of this projectile enter the nodes of a coefficient.
    pub(crate) fn yaw_reduction(self, coefficient: Coefficient) -> YawReduction {
        match self {
            Self::M118Match | Self::Sierra190Matchking | Self::Sierra168International => {
                match coefficient {
                    Coefficient::OverturningMoment => YawReduction::ReducedToZeroYaw,
                    Coefficient::LiftForce => YawReduction::NoSignificantYawDependenceReported,
                }
            }
            Self::BallM33 | Self::ApiM8 | Self::ApitM20BurntTracer | Self::ApitM20LiveTracer => {
                YawReduction::RangeValuesBelow {
                    total_yaw: Angle::from_degrees(node::RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES),
                }
            }
            Self::BallSs109 | Self::BallM855 | Self::TracerL110 | Self::TracerM856 => {
                YawReduction::NoSignificantYawDependenceReported
            }
        }
    }

    /// The measured nodes of a coefficient against Mach number, in
    /// increasing order of Mach number. See [`CoefficientNode`] for how
    /// they are formed and what they are not.
    ///
    /// A round enters the nodes of a coefficient only if its value for
    /// that coefficient can be formed: the cell is printed and legible;
    /// for C_Mα of the 7.62 mm match bullets, the reduction to zero yaw
    /// ([`Round::zero_yaw_overturning_moment`]) is available as well; for
    /// the caliber .50 projectiles, the total angle of attack is below
    /// [`RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES`](crate::RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES).
    /// Other rounds are not used for that coefficient; they remain in
    /// [`rounds`](Self::rounds). The rounds of a node are named by
    /// [`CoefficientNode::rounds`], so the rounds left out are those of
    /// `rounds()` that no node names. In the data shipped, no round of
    /// BRL-MR-3733 with a printed C_Mα is left out.
    ///
    /// # Errors
    ///
    /// Returns [`Error::NotAvailable`] for
    /// [`ApitM20LiveTracer`](Self::ApitM20LiveTracer), whose firings gave
    /// drag only.
    pub fn nodes(&self, coefficient: Coefficient) -> Result<Vec<CoefficientNode>, Error> {
        node::nodes(*self, coefficient)
    }

    /// The nodes of a coefficient as a table against Mach number,
    /// interpolated linearly between the nodes and valid from the Mach
    /// number of the lowest node to that of the highest. Outside that
    /// interval the table returns
    /// [`openballistics::Error::MachOutOfRange`]: nothing is extrapolated.
    ///
    /// Between two nodes the value is a straight line, across gaps of up
    /// to 0.86 Mach (the C_Lα table of the Ball M855, from Mach 1.869 to
    /// 2.730; gaps above 0.7 Mach also occur in tables of the M118 Match,
    /// the API M8, the Ball SS-109 and the Tracer M856) and across the
    /// transonic region for all projectiles. The error of that line is
    /// not known; the
    /// reports print no functional form to put in its place. To use
    /// another interpolation, or to extend a table beyond the tested Mach
    /// numbers with values of your own, build a
    /// [`CoefficientTable`] from [`nodes`](Self::nodes).
    ///
    /// The table has the origin
    /// [`Given`](openballistics::stability::CoefficientOrigin::Given): it
    /// is this projectile's own measurement. Using it for a different
    /// projectile is borrowing, which this function does not mark: use
    /// [`borrow_for`](Self::borrow_for), whose tables are marked, or mark
    /// the table with [`CoefficientTable::marked_borrowed`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::NotAvailable`] where there are no nodes or only
    /// one.
    pub fn coefficient_table(&self, coefficient: Coefficient) -> Result<CoefficientTable, Error> {
        node::table(*self, coefficient)
    }

    /// The scatter of repeat shots of a coefficient: the pooled standard
    /// deviation of the rounds about the means of their nodes,
    ///
    /// s_p² = Σ_nodes Σ_rounds (x − x̄_node)² / ν, ν = Σ_nodes (n − 1),
    ///
    /// over the [nodes](Self::nodes) of at least two rounds, with the same
    /// round values the nodes average.
    ///
    /// It is a statistic of very few rounds, returned with its degrees of
    /// freedom ν, and never applied by this crate to anything. What it
    /// assumes and what it contains:
    ///
    /// - the same absolute scatter at every node, at every Mach number;
    /// - it contains more than measurement error: the variation of the
    ///   coefficient across the Mach numbers of a node (a node spans up to
    ///   0.086) and between the yaw levels of its rounds is in it too;
    /// - it is itself uncertain: for normal scatter of standard deviation
    ///   σ, ν s_p²/σ² follows the χ² distribution with ν degrees of
    ///   freedom, so the 95 % interval of σ/s_p is 0.45 to 31.9 for ν = 1,
    ///   0.57 to 3.7 for ν = 3 and 0.70 to 1.75 for ν = 10. ν ranges from 1
    ///   to 10 in the data shipped.
    ///
    /// # Errors
    ///
    /// Returns [`Error::NotAvailable`] where no node has two rounds (so
    /// there is no estimate at all), and for
    /// [`ApitM20LiveTracer`](Self::ApitM20LiveTracer).
    pub fn repeat_shot_scatter(
        &self,
        coefficient: Coefficient,
    ) -> Result<RepeatShotScatter, Error> {
        node::repeat_shot_scatter(*self, coefficient)
    }

    /// The scatter of the nodes of a coefficient as an uncertainty of its
    /// [table](Self::coefficient_table), from a standard deviation of a
    /// single round that **the caller gives** (in the coefficient's units):
    /// absolute, with a normal deviate, independent from node to node, with
    /// one knot at each node's Mach number and the standard deviation
    /// `round_standard_deviation`/√n for a node of n rounds (the standard
    /// deviation of a mean of n independent values).
    ///
    /// There is no default for the number. It can be the pooled
    /// [`repeat_shot_scatter`](Self::repeat_shot_scatter) (with its few
    /// degrees of freedom in mind), a figure from a similar projectile, or
    /// the caller's own. That the errors are normal and independent from
    /// round to round is assumed here; the reports state neither.
    ///
    /// What this does not contain:
    ///
    /// - a node of a single round has no scatter estimate of its own: its
    ///   standard deviation is whatever number was passed;
    /// - only the random part. A systematic error of the range or of the
    ///   data reduction, common to all nodes, is not in it; add a term that
    ///   is fully correlated across Mach number, with a figure of your own;
    /// - the bias of the caliber .50 nodes from the yaw of their rounds (see
    ///   [`YawReduction::RangeValuesBelow`]), which is one-sided and known
    ///   only as a bound. A caller can express such a bound as a fully
    ///   correlated absolute term with a deviate uniform on [0, 1]; that
    ///   every value up to the bound is equally likely is then the caller's
    ///   assumption;
    /// - the error of the straight line between two nodes.
    ///
    /// # Errors
    ///
    /// Returns [`Error::NotAvailable`] where the coefficient has no table
    /// (fewer than two nodes), and [`Error::Core`] unless the number is
    /// finite and positive.
    pub fn node_scatter_uncertainty(
        &self,
        coefficient: Coefficient,
        round_standard_deviation: f64,
    ) -> Result<CoefficientUncertainty, Error> {
        node::node_scatter_uncertainty(*self, coefficient, round_standard_deviation)
    }

    /// The normal force coefficient C_Nα against Mach number, as a table
    /// with one node at each lift force node ([`nodes`](Self::nodes)):
    ///
    /// C_Nα = C_Lα + C_D
    ///
    /// (R. L. McCoy, *Modern Exterior Ballistics*, (13.72)), with C_Lα the
    /// value of the node and C_D the mean of the drag coefficients the
    /// report prints for the rounds of that node. The table interpolates
    /// linearly and is not extrapolated, like
    /// [`coefficient_table`](Self::coefficient_table).
    ///
    /// The drag coefficient used is the range value of each round, at the
    /// yaw of that round, not a zero-yaw value: the reports do not print
    /// what is needed to reduce it (see
    /// [`yaw_drag_coefficient`](Self::yaw_drag_coefficient)). The relation
    /// holds at a yaw with a factor cos α_t on the lift (McCoy (13.66)),
    /// which is left out, so that the contribution of each round is too
    /// large by (1 − cos α_t) C_Lα of that round. The figures that follow
    /// are for the single round of largest yaw, and so bound the excess of
    /// a node, which is the mean over its rounds. With α_t the total angle
    /// of attack that the
    /// reports print for each round, the largest among the rounds of the
    /// lift force nodes is 18.29 degrees (round 13931 of the 190 Grain
    /// Sierra Matchking, at Mach 0.639): 1 − cos α_t is 5.05 % there, the
    /// term is 0.10, which is 4.7 % of the C_Nα of that node, and a C_Mα
    /// transferred by 0.11 calibre (the largest shift within the groups
    /// of similar projectiles of this crate) changes by 0.011, 0.3 % of
    /// its value. Next is the M118 Match with 10.80 degrees (round 13930):
    /// 1.8 %, 0.026 in C_Nα (1.6 %) and 0.1 % of such a C_Mα. For the
    /// other eight projectiles the largest is 7.79 degrees or less and the
    /// term at most 0.02 in C_Nα. The reports
    /// themselves relate their printed centre of pressure of the normal
    /// force to the other printed columns in this way: for every round
    /// with the four cells, CG + C_Mα/(C_Lα + C_D) reproduces the printed
    /// CP_N within the resolution of the printed numbers.
    ///
    /// This is the force that moves the overturning moment when the
    /// centre of gravity moves
    /// ([`openballistics::stability::transfer_moment_coefficient`]).
    ///
    /// The table has the origin
    /// [`Given`](openballistics::stability::CoefficientOrigin::Given): it
    /// is this projectile's own measurement. Using it for a different
    /// projectile is borrowing, which this function does not mark:
    /// [`borrow_for`](Self::borrow_for) returns the same points marked as
    /// borrowed ([`BorrowedCoefficients::normal_force_table`]), and
    /// [`CoefficientTable::marked_borrowed`] marks a table by hand.
    ///
    /// **Experimental.**
    ///
    /// # Errors
    ///
    /// Returns [`Error::NotAvailable`] for
    /// [`ApitM20LiveTracer`](Self::ApitM20LiveTracer), where there are
    /// fewer than two lift force nodes, and where a round of a node has no
    /// printed drag coefficient (no such round is in the data shipped).
    pub fn normal_force_table(&self) -> Result<CoefficientTable, Error> {
        node::normal_force_table(*self)
    }

    /// The measured overturning moment and lift force coefficients of this
    /// projectile, taken over for the caller's own projectile `own`, with
    /// the overturning moment moved to the centre of gravity of `own`.
    /// See [`BorrowedCoefficients`] for the model, for what is exact and
    /// what is not, and for how far the method was compared with
    /// measurements.
    ///
    /// That `own` has the external shape of this projectile is the
    /// caller's statement. Nothing here verifies it, and nothing is
    /// refused because the two bodies differ: the differences are
    /// returned as data ([`BorrowedCoefficients::differences`],
    /// [`BorrowedCoefficients::warnings`]). The choice of the reference is
    /// the caller's as well: no closest projectile is searched for.
    ///
    /// **Experimental.**
    ///
    /// # Errors
    ///
    /// Returns [`Error::NotAvailable`] where this projectile has no
    /// overturning moment, lift force or normal force table (the
    /// [`ApitM20LiveTracer`](Self::ApitM20LiveTracer)), and
    /// [`Error::Core`] with
    /// [`openballistics::Error::CoefficientTablesDoNotOverlap`] if its
    /// tables had no common interval of Mach number (they have one for
    /// every projectile shipped).
    pub fn borrow_for(&self, own: &OwnProjectile) -> Result<BorrowedCoefficients, Error> {
        borrow::borrow(*self, own)
    }

    /// The measured mass properties with the two coefficient tables this
    /// crate supports, the overturning moment C_Mα and the lift force
    /// C_Lα ([`coefficient_table`](Self::coefficient_table)), and nothing
    /// else.
    ///
    /// # What is usable at once, and what the caller must add
    ///
    /// The result gives the gyroscopic stability factor at a Mach number
    /// within the tables and the aerodynamic jump. It does not run any
    /// trajectory model of `openballistics` by itself, because the reports
    /// contain no spin damping coefficient C_lp, no Magnus force
    /// coefficient C_Npα and no pitch damping force. The missing tables
    /// stay missing (`openballistics::Error::MissingProjectileData`); the
    /// caller supplies them, from another source, with the `with_…`
    /// methods of [`SpinProperties`]:
    ///
    /// - modified point-mass model, classical yaw of repose: a zero-yaw
    ///   drag model and C_lp;
    /// - Bradley yaw of repose: also C_Npα;
    /// - Lieske–Reiter yaw of repose: also C_Npα and C_Mpα;
    /// - six degrees of freedom: C_lp, C_Npα, C_Nq + C_Nα̇, C_Mq + C_Mα̇,
    ///   C_Mpα, C_Dδ² and C_Mα2.
    ///
    /// A flight that leaves the Mach numbers of the tables stops with
    /// `openballistics::Error::MachOutOfRange`.
    ///
    /// The two tables have the origin
    /// [`Given`](openballistics::stability::CoefficientOrigin::Given):
    /// they are this projectile's own measurements, and results computed
    /// with them list nothing as borrowed. Setting them on the spin
    /// properties of a different projectile is borrowing, which this
    /// function does not mark: use [`borrow_for`](Self::borrow_for), whose
    /// tables are marked, or mark the tables with
    /// [`CoefficientTable::marked_borrowed`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::NotAvailable`] for
    /// [`ApitM20LiveTracer`](Self::ApitM20LiveTracer) (use
    /// [`PhysicalCharacteristics::spin_properties`] for its mass
    /// properties), and [`Error::Core`] if the library rejects the twist.
    pub fn spin_properties(&self, twist: Twist) -> Result<SpinProperties, Error> {
        let overturning_moment = self.coefficient_table(Coefficient::OverturningMoment)?;
        let lift_force = self.coefficient_table(Coefficient::LiftForce)?;
        Ok(self
            .physical_characteristics()
            .spin_properties(twist)?
            .with_overturning_moment(overturning_moment)
            .with_lift_force(lift_force))
    }
}

/// The average measured physical characteristics of a projectile: Table 1
/// of each report (BRL-MR-3733 p. 51, BRL-MR-3810 p. 55, BRL-MR-3476
/// p. 48). BRL-MR-3733 and BRL-MR-3810 state that each row is the average
/// of a sample of five projectiles.
///
/// The printed values are converted with exact factors, each in one
/// correctly rounded division: 1 mm = 10⁻³ m, 1 g = 10⁻³ kg,
/// 1 g·cm² = 10⁻⁷ kg·m².
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhysicalCharacteristics {
    table_name: &'static str,
    diameter: Printed,
    mass: Printed,
    center_of_gravity: Printed,
    axial: Printed,
    transverse: Printed,
}

impl PhysicalCharacteristics {
    /// The projectile as the table names it, for example `168 Sierra`.
    #[must_use]
    pub fn table_name(&self) -> &'static str {
        self.table_name
    }

    /// The reference diameter d (printed in millimetres to 0.01 mm): the
    /// reference length of every coefficient and one calibre.
    #[must_use]
    pub fn reference_diameter(&self) -> Length {
        Length::from_meters(self.diameter.scaled(3))
    }

    /// Half a unit of the last printed place of the reference diameter
    /// (0.005 mm).
    pub(crate) fn reference_diameter_resolution(&self) -> Length {
        // 5 / 10^(decimals + 1) mm, in metres: one exact division.
        Length::from_meters(5.0 / power_of_ten(u32::from(self.diameter.decimals()) + 4))
    }

    /// The mass (printed in grams to 0.01 g).
    #[must_use]
    pub fn mass(&self) -> Mass {
        Mass::from_kilograms(self.mass.scaled(3))
    }

    /// The distance of the centre of gravity from the base, in calibres,
    /// as printed (to 0.01 calibre). The moment coefficients of the
    /// rounds are about this point.
    #[must_use]
    pub fn center_of_gravity_calibers(&self) -> f64 {
        self.center_of_gravity.value()
    }

    /// The distance of the centre of gravity from the base: the printed
    /// calibres times the printed reference diameter.
    #[must_use]
    pub fn center_of_gravity_from_base(&self) -> Length {
        // Both factors are printed decimals, so their product is an exact
        // integer over a power of ten: one correctly rounded division.
        let (calibers, caliber_decimals) = self.center_of_gravity.number();
        let (diameter, diameter_decimals) = self.diameter.number();
        let digits = i64::from(calibers) * i64::from(diameter);
        let decimals = u32::from(caliber_decimals) + u32::from(diameter_decimals) + 3;
        // The product of the printed digits is far below 2⁵³, so the
        // conversion to f64 is exact.
        let numerator = digits as f64;
        let power = power_of_ten(decimals);
        Length::from_meters(numerator / power)
    }

    /// The distance of the centre of gravity from the nose tip, in
    /// calibres: the total length of the sketch (`shape`, of the same
    /// projectile: [`ReferenceProjectile::external_shape`]) minus the
    /// printed distance from the base. Both are printed to 0.01 calibre,
    /// and the difference is formed exactly from the printed digits.
    ///
    /// The two numbers come from different places of a report: the centre
    /// of gravity is an average of measured projectiles (Table 1), the
    /// length a dimension of a drawing.
    ///
    /// **Experimental.**
    #[must_use]
    pub fn center_of_gravity_from_nose_calibers(&self, shape: &ExternalShape) -> f64 {
        let (length, length_decimals) = shape.total_length_number();
        let (base, base_decimals) = self.center_of_gravity.number();
        let decimals = length_decimals.max(base_decimals);
        // Integers far below 2⁵³: the products and their difference are
        // exact, and the one division is correctly rounded.
        let digits = f64::from(length)
            * power_of_ten(u32::from(decimals.saturating_sub(length_decimals)))
            - f64::from(base) * power_of_ten(u32::from(decimals.saturating_sub(base_decimals)));
        digits / power_of_ten(u32::from(decimals))
    }

    /// The axial moment of inertia I_x, about the axis of symmetry
    /// (printed in g·cm²).
    #[must_use]
    pub fn axial_moment_of_inertia(&self) -> MomentOfInertia {
        MomentOfInertia::from_kilogram_square_meters(self.axial.scaled(7))
    }

    /// The transverse moment of inertia I_y, about an axis through the
    /// centre of gravity (printed in g·cm²).
    #[must_use]
    pub fn transverse_moment_of_inertia(&self) -> MomentOfInertia {
        MomentOfInertia::from_kilogram_square_meters(self.transverse.scaled(7))
    }

    /// The mass, reference diameter and moments of inertia as
    /// [`SpinProperties`] for a twist, without any coefficient table.
    ///
    /// # Errors
    ///
    /// Returns the library's error if it rejects the values.
    pub fn spin_properties(&self, twist: Twist) -> Result<SpinProperties, openballistics::Error> {
        SpinProperties::new(
            self.mass(),
            self.reference_diameter(),
            self.axial_moment_of_inertia(),
            self.transverse_moment_of_inertia(),
            twist,
        )
    }
}

#[cfg(feature = "serde")]
impl serde::Serialize for PhysicalCharacteristics {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let mut state = serializer.serialize_struct("PhysicalCharacteristics", 7)?;
        state.serialize_field("table_name", self.table_name)?;
        state.serialize_field("reference_diameter", &self.reference_diameter())?;
        state.serialize_field("mass", &self.mass())?;
        state.serialize_field(
            "center_of_gravity_calibers",
            &self.center_of_gravity_calibers(),
        )?;
        state.serialize_field(
            "center_of_gravity_from_base",
            &self.center_of_gravity_from_base(),
        )?;
        state.serialize_field("axial_moment_of_inertia", &self.axial_moment_of_inertia())?;
        state.serialize_field(
            "transverse_moment_of_inertia",
            &self.transverse_moment_of_inertia(),
        )?;
        state.end()
    }
}

/// A coefficient for which a report prints one value for supersonic and
/// one for subsonic speeds.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct BySpeedRegime {
    supersonic: f64,
    subsonic: f64,
}

impl BySpeedRegime {
    const fn new(supersonic: f64, subsonic: f64) -> Self {
        Self {
            supersonic,
            subsonic,
        }
    }

    /// The value the report prints for supersonic speeds.
    #[must_use]
    pub fn supersonic(&self) -> f64 {
        self.supersonic
    }

    /// The value the report prints for subsonic speeds.
    #[must_use]
    pub fn subsonic(&self) -> f64 {
        self.subsonic
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The groups of rows of the tables of BRL-MR-3476 are named as the
    /// arrays that are cut from them, and the tables of flight motion
    /// parameters are grouped like those of aerodynamic coefficients.
    #[test]
    fn round_ranges_match_the_printed_projectile_types() {
        assert_eq!(SS109_ROWS.0, "SS-109");
        assert_eq!(M855_ROWS.0, "M855");
        assert_eq!(L110_ROWS.0, "L110");
        assert_eq!(M856_ROWS.0, "M856");
        assert_eq!(brl_mr_3476::TABLE_5_GROUPS, brl_mr_3476::TABLE_3_GROUPS);
        assert_eq!(brl_mr_3476::TABLE_6_GROUPS, brl_mr_3476::TABLE_4_GROUPS);
        assert_eq!(SS109_ROUNDS.len(), 12);
        assert_eq!(M855_ROUNDS.len(), 7);
        assert_eq!(L110_ROUNDS.len(), 7);
        assert_eq!(M856_ROUNDS.len(), 9);
    }

    /// Each projectile is given the sketch of its own name, or the one
    /// sketch of its report.
    #[test]
    fn sketches_belong_to_their_projectiles() {
        for projectile in ReferenceProjectile::all() {
            let name = projectile.sketch().name;
            assert!(
                name == projectile.entry().physical.name
                    || (name.is_empty() && projectile.source().report_number() == "BRL-MR-3810"),
                "{projectile:?}: {name}"
            );
        }
    }
}
