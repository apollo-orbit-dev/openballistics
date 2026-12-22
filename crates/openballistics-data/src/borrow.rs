// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Taking over the measured lift force and overturning moment coefficients
//! of a reference projectile for another projectile of similar shape.

use alloc::vec::Vec;

use openballistics::drag::Interpolation;
use openballistics::estimation::{Profile, ProfileSegment, ProjectileGeometry};
use openballistics::stability::{
    CenterOfGravityShift, CoefficientKind, CoefficientTable, SpinProperties, shift_uncertainty,
    transfer_moment_coefficient,
};
use openballistics::statistics::standard_error_of_mean;
use openballistics::uncertainty::{
    CoefficientUncertainties, CoefficientUncertainty, MachCorrelation, MachProfile,
};
use openballistics::units::{Angle, Length};

use crate::ReferenceProjectile;
use crate::error::Error;
use crate::node::{self, Coefficient, CoefficientNode, YawReduction};

/// The largest difference in total length, in calibres, between two
/// projectiles of one group in the comparison of the projectiles of this
/// crate with one another (see [`BorrowedCoefficients`]): 4.31 against
/// 3.98 calibres, the 190 Grain Sierra Matchking and the 168 Grain Sierra
/// International. It says how far the comparison looked, not how far the
/// method is accurate.
///
/// **Experimental.**
pub const STUDY_SPAN_TOTAL_LENGTH_CALIBERS: f64 = 0.33;

/// The largest difference in nose length, in calibres, within a group of
/// the comparison (2.26 against 2.09, the same two bullets). See
/// [`STUDY_SPAN_TOTAL_LENGTH_CALIBERS`].
///
/// **Experimental.**
pub const STUDY_SPAN_NOSE_LENGTH_CALIBERS: f64 = 0.17;

/// The largest difference in boattail length, in calibres, within a group
/// of the comparison (0.74 against 0.51, the M118 Match and the 168 Grain
/// Sierra International). See [`STUDY_SPAN_TOTAL_LENGTH_CALIBERS`].
///
/// **Experimental.**
pub const STUDY_SPAN_BOATTAIL_LENGTH_CALIBERS: f64 = 0.23;

/// The largest difference in boattail angle, in degrees, within a group of
/// the comparison (13° against 9°30′, the 168 Grain Sierra International
/// and the M118 Match). See [`STUDY_SPAN_TOTAL_LENGTH_CALIBERS`].
///
/// **Experimental.**
pub const STUDY_SPAN_BOATTAIL_ANGLE_DEGREES: f64 = 3.5;

/// The largest difference in meplat diameter, in calibres, within a group
/// of the comparison (0.25 against 0.18, the same two bullets). See
/// [`STUDY_SPAN_TOTAL_LENGTH_CALIBERS`].
///
/// **Experimental.**
pub const STUDY_SPAN_MEPLAT_DIAMETER_CALIBERS: f64 = 0.07;

/// The largest difference in ogive radius, in calibres, within a group of
/// the comparison (8.80 against 7.00, the 190 Grain Sierra Matchking and
/// the other two 7.62 mm bullets). See
/// [`STUDY_SPAN_TOTAL_LENGTH_CALIBERS`].
///
/// **Experimental.**
pub const STUDY_SPAN_OGIVE_RADIUS_CALIBERS: f64 = 1.80;

/// The largest shift of the centre of gravity, in calibres, within a group
/// of the comparison (2.50 against 2.39 calibres from the nose tip, the
/// 190 Grain Sierra Matchking and the M118 Match). See
/// [`STUDY_SPAN_TOTAL_LENGTH_CALIBERS`].
///
/// **Experimental.**
pub const STUDY_SPAN_CENTER_OF_GRAVITY_SHIFT_CALIBERS: f64 = 0.11;

/// What a difference may exceed its span by before it is reported as
/// outside it: a billionth of a calibre (or of a degree), far below the
/// resolution of any dimension, so that the rounding of a difference of
/// two decimal numbers does not put a body that is exactly at a span
/// outside it.
const COMPARISON_SLACK: f64 = 1e-9;

/// The caller's own projectile, as far as the borrowing needs it: its
/// geometry and the position of its centre of gravity.
///
/// The geometry is that of the drag estimator
/// ([`ProjectileGeometry`]): reference diameter, total length, nose length,
/// headshape, boattail and meplat. Only the total length and the centre of
/// gravity enter the borrowed coefficients (through the shift of the
/// centre of gravity); the other dimensions are compared with those of the
/// reference and reported.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct OwnProjectile {
    geometry: ProjectileGeometry,
    center_of_gravity_from_base: Length,
    ogive_radius: Option<f64>,
}

impl OwnProjectile {
    /// A projectile of the given geometry whose centre of gravity lies
    /// `center_of_gravity_from_base` ahead of its base, measured or
    /// computed (for example by
    /// [`openballistics::estimation::Body::mass_properties`]).
    ///
    /// # Errors
    ///
    /// Returns [`Error::Core`] with
    /// [`openballistics::Error::InvalidParameter`] unless the centre of
    /// gravity is finite and inside the body (more than 0 and less than
    /// the total length), and if no circular arc has the headshape of the
    /// geometry (see [`ogive_radius_calibers`](Self::ogive_radius_calibers)).
    pub fn new(
        geometry: ProjectileGeometry,
        center_of_gravity_from_base: Length,
    ) -> Result<Self, Error> {
        let position = center_of_gravity_from_base.meters();
        let length = geometry.total_length() * geometry.reference_diameter().meters();
        if !(position.is_finite() && position > 0.0 && position < length) {
            return Err(Error::Core(openballistics::Error::InvalidParameter {
                parameter: "centre of gravity from the base",
                value: position,
                expected: "a finite distance from the base inside the body: more than 0 and less \
                           than the total length (m)",
            }));
        }
        Ok(Self {
            geometry,
            center_of_gravity_from_base,
            ogive_radius: ogive_radius(&geometry)?,
        })
    }

    /// The geometry.
    #[must_use]
    pub fn geometry(&self) -> &ProjectileGeometry {
        &self.geometry
    }

    /// The distance of the centre of gravity from the base.
    #[must_use]
    pub fn center_of_gravity_from_base(&self) -> Length {
        self.center_of_gravity_from_base
    }

    /// The distance of the centre of gravity from the nose tip, in
    /// calibres: the total length minus the distance from the base
    /// divided by the reference diameter.
    #[must_use]
    pub fn center_of_gravity_from_nose_calibers(&self) -> f64 {
        self.geometry.total_length()
            - self.center_of_gravity_from_base.meters()
                / self.geometry.reference_diameter().meters()
    }

    /// The radius of the ogive in calibres, or `None` for a conical nose
    /// (headshape 0): the radius of the circular arc that
    /// [`Profile::from_geometry`] builds for the nose, which is the arc
    /// through the edge of the meplat and the shoulder whose radius R
    /// satisfies R_T/R = headshape (R. L. McCoy, *"MC DRAG" – A Computer
    /// Program for Estimating the Drag Coefficients of Projectiles*, BRL
    /// Technical Report ARBRL-TR-02293, 1981, Eq. 20). Without a meplat it
    /// is (L_N² + ¼)/headshape.
    #[must_use]
    pub fn ogive_radius_calibers(&self) -> Option<f64> {
        self.ogive_radius
    }
}

/// The ogive radius of a geometry in calibres; see
/// [`OwnProjectile::ogive_radius_calibers`].
fn ogive_radius(geometry: &ProjectileGeometry) -> Result<Option<f64>, openballistics::Error> {
    // The headshape is from 0 to 1, and 0 is the cone.
    if geometry.headshape() <= 0.0 {
        return Ok(None);
    }
    // The rotating band is not part of the profile and does not change
    // the nose.
    let profile = Profile::from_geometry(&geometry.with_band_diameter(1.0)?)?;
    Ok(match profile.segments().first() {
        Some(ProfileSegment::Arc { arc_radius, .. }) => {
            Some(arc_radius.meters() / geometry.reference_diameter().meters())
        }
        _ => None,
    })
}

/// The differences between the caller's projectile and the reference: each
/// is the caller's value minus the reference's, in calibres of each body's
/// own diameter unless stated otherwise.
///
/// These are data. They compare six dimensions of a sketch, not two
/// profiles, and none of them enters the borrowed coefficients except the
/// shift of the centre of gravity.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct ShapeDifferences {
    total_length: f64,
    nose_length: f64,
    boattail_length: f64,
    boattail_angle: Option<Angle>,
    meplat_diameter: Option<f64>,
    ogive_radius: Option<f64>,
    diameter_ratio: f64,
    center_of_gravity_shift: CenterOfGravityShift,
    own_center_of_gravity_from_nose: f64,
    reference_center_of_gravity_from_nose: f64,
}

impl ShapeDifferences {
    /// The difference in total length, calibres.
    #[must_use]
    pub fn total_length_calibers(&self) -> f64 {
        self.total_length
    }

    /// The difference in nose length, calibres.
    #[must_use]
    pub fn nose_length_calibers(&self) -> f64 {
        self.nose_length
    }

    /// The difference in boattail length, calibres (a body without a
    /// boattail has the length 0).
    #[must_use]
    pub fn boattail_length_calibers(&self) -> f64 {
        self.boattail_length
    }

    /// The difference in boattail angle
    /// ([`ProjectileGeometry::boattail_angle`] minus the angle of the
    /// reference's sketch), or `None` if the reference's sketch gives no
    /// angle (a rounded boattail) or the caller's body has no boattail.
    #[must_use]
    pub fn boattail_angle(&self) -> Option<Angle> {
        self.boattail_angle
    }

    /// The difference in meplat diameter, calibres, or `None` if the
    /// reference's sketch gives none.
    #[must_use]
    pub fn meplat_diameter_calibers(&self) -> Option<f64> {
        self.meplat_diameter
    }

    /// The difference in ogive radius, calibres
    /// ([`OwnProjectile::ogive_radius_calibers`] minus the radius of the
    /// reference's sketch), or `None` if the caller's nose is a cone.
    #[must_use]
    pub fn ogive_radius_calibers(&self) -> Option<f64> {
        self.ogive_radius
    }

    /// The caller's reference diameter divided by the reference's.
    #[must_use]
    pub fn diameter_ratio(&self) -> f64 {
        self.diameter_ratio
    }

    /// The shift of the centre of gravity from the reference's to the
    /// caller's, both measured from the nose tip in calibres of their own
    /// body, positive toward the tail. This is the shift the overturning
    /// moment was transferred by.
    #[must_use]
    pub fn center_of_gravity_shift(&self) -> CenterOfGravityShift {
        self.center_of_gravity_shift
    }

    /// The caller's centre of gravity, calibres from the nose tip.
    #[must_use]
    pub fn own_center_of_gravity_from_nose_calibers(&self) -> f64 {
        self.own_center_of_gravity_from_nose
    }

    /// The reference's centre of gravity, calibres from the nose tip
    /// ([`crate::PhysicalCharacteristics::center_of_gravity_from_nose_calibers`]).
    #[must_use]
    pub fn reference_center_of_gravity_from_nose_calibers(&self) -> f64 {
        self.reference_center_of_gravity_from_nose
    }
}

/// A statement about borrowed coefficients that the caller should know.
///
/// The `…OutsideStudy` warnings say that a difference between the caller's
/// projectile and the reference is larger than any within a group of the
/// comparison described at [`BorrowedCoefficients`]; each carries the
/// difference and the span it exceeds (a `STUDY_SPAN_…` constant of this
/// crate). They are statements about how far that comparison looked.
/// **They are not statements about accuracy**: a difference inside every
/// span does not make the borrowed coefficients right, and nothing is
/// refused because of one outside.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
#[non_exhaustive]
pub enum BorrowWarning {
    /// The total lengths differ by more than
    /// [`STUDY_SPAN_TOTAL_LENGTH_CALIBERS`].
    TotalLengthDifferenceOutsideStudy {
        /// The caller's value minus the reference's, calibres.
        difference: f64,
        /// The span exceeded, calibres.
        study_span: f64,
    },
    /// The nose lengths differ by more than
    /// [`STUDY_SPAN_NOSE_LENGTH_CALIBERS`]. In the comparison, a
    /// difference of half a calibre made the transferred overturning
    /// moment worse than the untransferred one.
    NoseLengthDifferenceOutsideStudy {
        /// The caller's value minus the reference's, calibres.
        difference: f64,
        /// The span exceeded, calibres.
        study_span: f64,
    },
    /// The boattail lengths differ by more than
    /// [`STUDY_SPAN_BOATTAIL_LENGTH_CALIBERS`].
    BoattailLengthDifferenceOutsideStudy {
        /// The caller's value minus the reference's, calibres.
        difference: f64,
        /// The span exceeded, calibres.
        study_span: f64,
    },
    /// The boattail angles differ by more than
    /// [`STUDY_SPAN_BOATTAIL_ANGLE_DEGREES`].
    BoattailAngleDifferenceOutsideStudy {
        /// The caller's value minus the reference's.
        difference: Angle,
        /// The span exceeded.
        study_span: Angle,
    },
    /// The meplat diameters differ by more than
    /// [`STUDY_SPAN_MEPLAT_DIAMETER_CALIBERS`].
    MeplatDifferenceOutsideStudy {
        /// The caller's value minus the reference's, calibres.
        difference: f64,
        /// The span exceeded, calibres.
        study_span: f64,
    },
    /// The ogive radii differ by more than
    /// [`STUDY_SPAN_OGIVE_RADIUS_CALIBERS`].
    OgiveRadiusDifferenceOutsideStudy {
        /// The caller's value minus the reference's, calibres.
        difference: f64,
        /// The span exceeded, calibres.
        study_span: f64,
    },
    /// The centre of gravity was shifted by more than
    /// [`STUDY_SPAN_CENTER_OF_GRAVITY_SHIFT_CALIBERS`].
    CenterOfGravityShiftOutsideStudy {
        /// The shift, calibres, positive toward the tail.
        shift: f64,
        /// The span exceeded, calibres.
        study_span: f64,
    },
    /// The reference diameters differ by more than half a unit of the last
    /// place the reference's report prints (0.005 mm). No correction for
    /// calibre or Reynolds number is made, and the comparison contains a
    /// single pair of different calibres.
    DifferentDiameter {
        /// The caller's diameter divided by the reference's.
        ratio: f64,
    },
    /// The boattails cannot be compared by an angle: the reference's
    /// sketch shows a rounded boattail without an angle (the 5.56 mm
    /// tracers), or the caller's body has no boattail.
    BoattailShapeNotComparable,
    /// The nodes of the reference are range values at the yaw of the
    /// rounds, not reduced to zero yaw (the caliber .50 projectiles): the
    /// overturning moment is biased low and the lift force high; see
    /// [`YawReduction::RangeValuesBelow`] for the bounds.
    ReferenceNodesNotReducedToZeroYaw,
    /// Nodes of the reference that the borrowed table of `coefficient`
    /// rests on consist of a single round, with the whole scatter of one
    /// flight and no estimate of it.
    SingleRoundNodes {
        /// The coefficient.
        coefficient: Coefficient,
        /// The number of such nodes among
        /// [`BorrowedCoefficients::nodes`].
        count: usize,
    },
    /// The largest gap in Mach number between two neighbouring nodes of the
    /// reference that the borrowed table of `coefficient` rests on. The
    /// table is a straight line across it, whose error is not known.
    /// Always present: it describes the table and judges nothing.
    LargestNodeGap {
        /// The coefficient.
        coefficient: Coefficient,
        /// The Mach number of the node below the gap.
        from: f64,
        /// The Mach number of the node above the gap.
        to: f64,
    },
}

impl BorrowWarning {
    /// Whether this is one of the warnings that a difference is outside the
    /// span of the comparison, or that the diameters differ.
    fn is_outside_study(&self) -> bool {
        matches!(
            self,
            Self::TotalLengthDifferenceOutsideStudy { .. }
                | Self::NoseLengthDifferenceOutsideStudy { .. }
                | Self::BoattailLengthDifferenceOutsideStudy { .. }
                | Self::BoattailAngleDifferenceOutsideStudy { .. }
                | Self::MeplatDifferenceOutsideStudy { .. }
                | Self::OgiveRadiusDifferenceOutsideStudy { .. }
                | Self::CenterOfGravityShiftOutsideStudy { .. }
                | Self::DifferentDiameter { .. }
        )
    }
}

/// The lift force and overturning moment coefficients of a reference
/// projectile, taken over for the caller's projectile
/// ([`ReferenceProjectile::borrow_for`]).
///
/// **This is a named approximation, and nothing in this library uses it
/// unless the caller asks for it.** It is not a substitute for measured
/// coefficients of the caller's projectile.
///
/// # The model
///
/// - The lift force coefficient C_Lα is the reference's, unchanged: a
///   force coefficient does not depend on where the centre of gravity is.
/// - The overturning moment coefficient is the reference's, moved to the
///   caller's centre of gravity
///   ([`transfer_moment_coefficient`]; R. L. McCoy, *Modern Exterior
///   Ballistics*, Table 2.1):
///
///   Ĉ_Mα = C_Mα + Δ C_Nα,
///
///   with Δ the caller's centre of gravity minus the reference's, both
///   measured from the nose tip in calibres of their own body, positive
///   toward the tail, and C_Nα = C_Lα + C_D the reference's own normal
///   force coefficient ([`ReferenceProjectile::normal_force_table`]). The
///   drag in it is the reference's, as measured at the yaw of its rounds;
///   the caller's drag does not enter.
/// - Nothing else is taken over. Mass, diameter, moments of inertia,
///   twist, drag and every other coefficient are the caller's.
///
/// Both tables cover the Mach numbers common to the reference's
/// overturning moment and lift force nodes and nothing beyond them: no
/// table is extended and nothing is extrapolated. A flight that leaves
/// that range stops with [`openballistics::Error::MachOutOfRange`]. Both
/// tables are marked as borrowed
/// ([`openballistics::stability::CoefficientOrigin::Borrowed`], with the
/// name of the reference). Three results computed with them repeat the
/// mark: every [`openballistics::trajectory::TrajectoryPoint`], a
/// [`openballistics::uncertainty::MonteCarloResult`] and an
/// [`openballistics::uncertainty::ErrorBudget`] (their field
/// `coefficient_origins`). Results that are plain numbers do not (a zero
/// angle, zero ranges, a lead, a truing fit, a nominal impact,
/// sensitivities): for those, read
/// [`openballistics::trajectory::Shot::coefficient_origins`] or
/// [`openballistics::uncertainty::UncertaintyAnalysis::coefficient_origins`].
///
/// # What is exact and what is not
///
/// The transfer of the moment is exact for one external shape. Everything
/// else is the approximation:
///
/// - **The shape.** That the caller's projectile has the reference's
///   external shape is the caller's statement and is not verified. For a
///   shape that is only similar, both the borrowed normal force and the
///   position at which it acts are wrong by amounts this library cannot
///   know. No correction for a different length, nose or boattail is made:
///   the reference's coefficients are used as they are.
/// - **The datum.** For two bodies of different length, laying the nose
///   tips on one another to form Δ is a choice. In the comparison below it
///   did far better than laying the bases on one another.
/// - **Calibre.** No correction for diameter or Reynolds number is made.
/// - **The reference's own limits** carry over unchanged: the nodes of the
///   caliber .50 projectiles are not reduced to zero yaw, nodes of a
///   single round carry the scatter of one flight, the tables are straight
///   lines across gaps of up to 0.86 Mach, and the drag in C_Nα is a range
///   value at yaw, taken as a straight line between the lift force nodes.
///   Sizes, for the largest shift within the groups of similar projectiles
///   below (0.11 calibre): with the yaw drag coefficients that BRL-MR-3476
///   quotes ([`ReferenceProjectile::yaw_drag_coefficient`]) and the mean
///   squared yaw of the rounds (one measure of the yaw; the report does not
///   say which it used), the drag due to yaw is up to 0.11, about 5 % of
///   C_Nα, at the subsonic lift force nodes of the Ball M855 and the Tracer
///   M856, which is 0.012 in the transferred C_Mα; the printed drag of the
///   rounds of 6 degrees or less departs from the straight line between
///   the lift force nodes by up to 0.075 (APIT M20 near Mach 0.94), which
///   is at most 0.3 % of C_Mα; and the factor cos α_t left out of C_Nα
///   ([`ReferenceProjectile::normal_force_table`]) is at most 0.3 % of
///   C_Mα.
///
/// # How far it was compared with measurements
///
/// The only test available is to predict one projectile of this crate
/// from another and compare with its own measured nodes. The table gives,
/// for each ordered pair, the error (predicted − measured)/measured of the
/// overturning moment at the target's nodes inside the reference's Mach
/// range, as mean / root mean square / worst node in percent (number of
/// nodes), without and with the transfer, and that of the unchanged lift
/// force. ΔL, Δnose and Δbt are the differences in total, nose and
/// boattail length and Δ the shift of the centre of gravity, target minus
/// reference, in calibres. The split at Mach 1.2 is a choice made for
/// reporting.
///
/// | Reference → target | ΔL | Δnose | Δbt | Δ | C_Mα unchanged, M ≥ 1.2 | C_Mα transferred, M ≥ 1.2 | C_Mα transferred, M < 1.2 | C_Lα, M ≥ 1.2 | C_Lα, M < 1.2 |
/// |---|---|---|---|---|---|---|---|---|---|
/// | **One exterior contour (caliber .50)** | | | | | | | | | |
/// | Ball M33 → API M8 | 0 | 0 | 0 | −0.01 | +3.3/3.5/+5.2 (3) | +2.5/2.8/+4.3 (3) | +0.7/6.7/−12.1 (5) | −5.6/7.2/−10.4 (3) | +1.9/4.7/+7.2 (4) |
/// | Ball M33 → APIT M20 | 0 | 0 | 0 | −0.10 | +12.7/12.7/+13.9 (5) | +4.5/4.6/+5.4 (5) | +5.1/5.9/+10.2 (5) | +0.9/11.9/+21.1 (5) | +7.2/8.5/+13.4 (3) |
/// | API M8 → Ball M33 | 0 | 0 | 0 | +0.01 | −2.8/2.9/−4.4 (4) | −2.0/2.2/−3.5 (4) | +2.2/6.2/+10.4 (3) | +2.0/5.4/+7.3 (4) | +0.1/3.6/−4.8 (3) |
/// | API M8 → APIT M20 | 0 | 0 | 0 | −0.09 | +9.8/9.9/+11.1 (5) | +2.3/2.9/+3.8 (5) | +7.0/9.5/+15.9 (4) | +2.9/13.8/+26.1 (5) | +3.9/6.2/+9.0 (3) |
/// | APIT M20 → Ball M33 | 0 | 0 | 0 | +0.10 | −11.1/11.2/−11.9 (3) | −4.6/4.7/−5.1 (3) | −4.8/4.8/−5.1 (3) | −6.3/8.4/−12.7 (3) | −2.6/6.3/−10.7 (3) |
/// | APIT M20 → API M8 | 0 | 0 | 0 | +0.09 | −9.5/9.5/−9.7 (2) | −3.0/3.1/−3.9 (2) | −6.3/8.4/−14.1 (3) | −5.1/12.8/−16.8 (2) | −2.7/4.2/−6.8 (3) |
/// | **5.56 mm ball** | | | | | | | | | |
/// | SS-109 → M855 | −0.02 | −0.05 | −0.05 | −0.04 | +4.5/4.5/+4.5 (1) | −0.1/0.1/−0.1 (1) | +1.7/1.7/+2.0 (2) | +3.2/3.2/+3.2 (1) | −3.5/3.6/−4.6 (2) |
/// | M855 → SS-109 | +0.02 | +0.05 | +0.05 | +0.04 | −4.8/4.8/−5.2 (3) | −0.4/0.6/−0.8 (3) | −5.2/6.2/−8.6 (2) | −5.4/5.8/−7.5 (2) | +6.3/7.9/+11.0 (2) |
/// | **7.62 mm match** | | | | | | | | | |
/// | M118 → 190 Sierra | +0.12 | −0.07 | −0.05 | +0.11 | −7.5/7.5/−9.2 (4) | +2.5/2.5/+3.0 (4) | +1.7/1.7/+1.7 (1) | −2.7/7.4/−14.6 (4) | −8.4/8.4/−8.4 (1) |
/// | M118 → 168 Sierra | −0.21 | +0.10 | −0.23 | +0.05 | −3.7/3.7/−4.3 (2) | +0.9/1.0/+1.3 (2) | +6.3/6.5/+7.8 (2) | +5.3/8.1/+11.4 (2) | −4.0/4.2/−5.0 (2) |
/// | 190 Sierra → M118 | −0.12 | +0.07 | +0.05 | −0.11 | +7.7/7.7/+8.0 (2) | −2.7/2.8/−3.2 (2) | −1.4/1.7/−2.3 (2) | −2.9/2.9/−2.9 (1) | +15.1/15.2/+17.3 (2) |
/// | 190 Sierra → 168 Sierra | −0.33 | +0.17 | −0.18 | −0.06 | +3.7/3.8/+4.2 (2) | −1.7/1.9/−2.5 (2) | +4.5/4.6/+5.6 (3) | +3.6/6.2/+8.6 (2) | +11.8/13.6/+19.1 (3) |
/// | 168 Sierra → M118 | +0.21 | −0.10 | +0.23 | −0.05 | +4.1/4.2/+5.2 (3) | −1.0/1.1/−1.5 (3) | −5.9/6.1/−7.5 (2) | −3.7/7.6/−10.3 (2) | +5.1/5.8/+8.0 (2) |
/// | 168 Sierra → 190 Sierra | +0.33 | −0.17 | +0.18 | +0.06 | −4.4/4.5/−5.2 (5) | +1.2/1.7/+2.7 (5) | −5.1/5.1/−5.1 (1) | −6.2/8.0/−12.3 (4) | −3.2/3.2/−3.2 (1) |
/// | **5.56 mm tracers** | | | | | | | | | |
/// | L110 → M856 | +0.05 | +0.28 | +0.11 | 0.00 | −10.3/10.3/−10.3 (1) | −10.3/10.3/−10.3 (1) | none | +1.1/1.1/+1.1 (1) | none |
/// | M856 → L110 | −0.05 | −0.28 | −0.11 | 0.00 | +3.4/6.0/+8.4 (2) | +3.4/6.0/+8.4 (2) | none | −5.1/5.2/−6.2 (2) | none |
/// | **Different calibre, similar proportions** | | | | | | | | | |
/// | M118 → Ball M33 | +0.27 | +0.40 | +0.04 | +0.29 | −20.0/20.1/−21.0 (3) | +1.2/2.0/+3.3 (3) | −7.1/8.6/−12.8 (3) | +6.0/7.1/+10.6 (3) | +3.9/4.6/+6.1 (3) |
/// | Ball M33 → M118 | −0.27 | −0.40 | −0.04 | −0.29 | +26.4/26.4/+27.5 (3) | −0.5/2.0/−2.6 (3) | +7.6/7.8/+9.4 (2) | −10.2/10.2/−10.5 (2) | +1.7/3.0/+4.1 (2) |
/// | **Not similar** | | | | | | | | | |
/// | SS-109 → 168 Sierra | −0.09 | −0.50 | +0.06 | −0.11 | −3.1/3.8/−5.5 (3) | −14.4/14.4/−15.4 (3) | −13.1/13.2/−14.6 (2) | +8.1/9.8/+15.2 (3) | +18.6/19.1/+23.9 (3) |
/// | 168 Sierra → SS-109 | +0.09 | +0.50 | −0.06 | +0.11 | +2.5/2.6/+3.3 (2) | +14.2/14.2/+14.8 (2) | +11.8/11.8/+11.8 (1) | −7.0/7.0/−7.0 (1) | −11.8/11.8/−11.8 (1) |
/// | SS-109 → L110 | +1.06 | −0.02 | −0.19 | +0.06 | +10.0/10.0/+10.7 (2) | +17.6/17.6/+18.0 (2) | none | −6.4/6.4/−7.4 (2) | none |
/// | L110 → SS-109 | −1.06 | +0.02 | +0.19 | −0.06 | −10.0/10.0/−10.0 (1) | −17.2/17.2/−17.2 (1) | none | none | none |
///
/// With the bases laid on one another instead of the nose tips, the
/// 7.62 mm pairs have a root mean square error of 7.5 to 29.6 % over all
/// Mach numbers, against 2.3 to 4.6 % with the nose tips.
///
/// For scale, the scatter of the measurements themselves: the pooled
/// standard deviation of a single round about the mean of its node
/// ([`ReferenceProjectile::repeat_shot_scatter`]) is 0.009 to 0.127 in
/// C_Mα and 0.04 to 0.28 in C_Lα, from 1 to 10 degrees of freedom.
/// Divided by the largest and by the smallest node value of the same
/// projectile's table, that is:
///
/// - C_Mα: 0.3 to 2.1 % for nine of the projectiles, and 5.1 to 5.4 % for
///   the Tracer L110 (one degree of freedom);
/// - C_Lα: 1.5 to 2.2 % for the Tracer M856, 9 to 17 % for the 190 Grain
///   Sierra Matchking (one degree of freedom) and 3 to 13 % for the other
///   six; the Ball M855 and the Tracer L110 have no node of two rounds
///   and so no figure.
///
/// What the table shows:
///
/// - **One contour, different centres of gravity** (the three caliber .50
///   projectiles share one exterior, so this is the only test of the
///   exact part): above Mach 1.2 the transfer removes most of the
///   difference where the centres of gravity differ by a tenth of a
///   calibre (root mean square 9.5 to 12.7 % without it, 2.9 to 4.7 % with
///   it) but leaves a residual of 2 to 5 % of one sign for each pair,
///   larger than the scatter of repeat shots. Its cause cannot be
///   separated with these data: the centres of gravity are printed to
///   0.01 calibre, these nodes are not reduced to zero yaw, and the APIT
///   M20 has a burnt tracer cavity in its base.
/// - **Similar shapes of one calibre** (the 5.56 mm ball pair and the
///   three 7.62 mm match bullets): above Mach 1.2 the transferred C_Mα has
///   a root mean square error of 0.1 to 2.8 % with a worst node of 3.2 %,
///   against 3.7 to 7.7 % unchanged. Below Mach 1.2 it is 1.7 to 6.5 %
///   with a worst node of 8.6 %, and the transfer does not always help.
/// - **The nose length matters.** A difference of half a calibre makes the
///   transferred C_Mα wrong by 12 to 15 %, worse than unchanged; a
///   difference of 1.06 calibres in total length, by 17 %.
/// - **The lift force** differs by 3 to 15 % (root mean square) between
///   similar projectiles, with a worst node of 26 %. That is the size of
///   the scatter of the measured C_Lα itself, so the comparison cannot
///   tell a difference of shape from measurement noise.
///
/// What it supports and what it does not: it is eight pairs of one
/// calibre, one to five nodes in each cell, from three reports of one
/// author and one range. It is an indication of size, not a bound, and
/// not a validation for any other projectile. It supports no threshold of
/// similarity and no default uncertainty, and this library has neither:
/// see [`warnings`](Self::warnings) and
/// [`node_scatter_uncertainties`](Self::node_scatter_uncertainties).
///
/// # Uncertainty
///
/// Four sources can be told apart, and the caller gives the number for
/// each:
///
/// 1. the scatter of the reference's nodes
///    ([`node_scatter_uncertainties`](Self::node_scatter_uncertainties));
/// 2. the uncertainty of the shift, which contains the error of the
///    caller's own centre of gravity
///    ([`shift_uncertainty`](Self::shift_uncertainty));
/// 3. the difference of the two shapes. It has no constructor here and no
///    default: a caller who wants a term for it gives one of their own, for
///    example [`CoefficientUncertainty::relative`] on each of the two
///    tables, with the table above in view;
/// 4. everything the reference's data lack (see above), for which this
///    crate has no number.
///
/// **Experimental.**
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize))]
pub struct BorrowedCoefficients {
    reference: ReferenceProjectile,
    shift: CenterOfGravityShift,
    lift_force: CoefficientTable,
    overturning_moment: CoefficientTable,
    normal_force: CoefficientTable,
    lift_force_nodes: Vec<CoefficientNode>,
    overturning_moment_nodes: Vec<CoefficientNode>,
    /// Every lift force node of the reference: (Mach number, rounds).
    #[cfg_attr(feature = "serde", serde(skip))]
    lift_force_knots: Vec<(f64, usize)>,
    differences: ShapeDifferences,
    warnings: Vec<BorrowWarning>,
}

impl BorrowedCoefficients {
    /// The projectile the coefficients were measured on.
    #[must_use]
    pub fn reference(&self) -> ReferenceProjectile {
        self.reference
    }

    /// The shift of the centre of gravity the overturning moment was
    /// transferred by: the caller's position minus the reference's, both
    /// from the nose tip, in calibres, positive toward the tail.
    #[must_use]
    pub fn shift(&self) -> CenterOfGravityShift {
        self.shift
    }

    /// The lift force coefficient C_Lα: the reference's table
    /// ([`ReferenceProjectile::coefficient_table`]) on the
    /// [Mach range](Self::mach_range), with its values unchanged, marked
    /// as borrowed. Linear between its nodes, which are the two ends of
    /// the range and the reference's nodes between them.
    #[must_use]
    pub fn lift_force_table(&self) -> &CoefficientTable {
        &self.lift_force
    }

    /// The overturning moment coefficient about the caller's centre of
    /// gravity, Ĉ_Mα = C_Mα + Δ C_Nα, marked as borrowed. Linear between
    /// its nodes, which are the two ends of the
    /// [Mach range](Self::mach_range) and every node of the reference's
    /// C_Mα and C_Nα tables between them, so that it is the transfer of
    /// the two tables at every Mach number of the range.
    #[must_use]
    pub fn overturning_moment_table(&self) -> &CoefficientTable {
        &self.overturning_moment
    }

    /// The reference's normal force coefficient C_Nα
    /// ([`ReferenceProjectile::normal_force_table`]), over its own Mach
    /// range: the force that the transfer used. It is not a coefficient
    /// of any trajectory model; it is returned so that the transfer can be
    /// examined or repeated with another shift.
    ///
    /// Unlike the table of [`ReferenceProjectile::normal_force_table`],
    /// which has the same points, this one is marked as borrowed from the
    /// reference: it is another projectile's measurement offered for the
    /// caller's. A moment coefficient transferred with it
    /// ([`transfer_moment_coefficient`]) is therefore marked as borrowed
    /// too, whatever the origin of the moment table, by the rule that the
    /// stronger origin of the two inputs is kept.
    #[must_use]
    pub fn normal_force_table(&self) -> &CoefficientTable {
        &self.normal_force
    }

    /// The interval of Mach number that both borrowed tables cover: from
    /// the higher of the lowest nodes of the reference's C_Mα and C_Lα to
    /// the lower of their highest nodes. Nothing exists outside it.
    #[must_use]
    pub fn mach_range(&self) -> (f64, f64) {
        self.overturning_moment.mach_range()
    }

    /// The measured nodes of the reference that the borrowed table of
    /// `coefficient` rests on, in increasing order of Mach number: the
    /// nodes inside the [Mach range](Self::mach_range) and, where the
    /// range ends between two nodes, the node beyond that end, whose value
    /// the straight line to it depends on.
    ///
    /// The borrowed overturning moment also rests on the lift force nodes,
    /// through the normal force.
    #[must_use]
    pub fn nodes(&self, coefficient: Coefficient) -> &[CoefficientNode] {
        match coefficient {
            Coefficient::OverturningMoment => &self.overturning_moment_nodes,
            Coefficient::LiftForce => &self.lift_force_nodes,
        }
    }

    /// The largest gap in Mach number between two neighbouring
    /// [nodes](Self::nodes) of `coefficient`.
    #[must_use]
    pub fn largest_node_gap(&self, coefficient: Coefficient) -> f64 {
        largest_gap(self.nodes(coefficient)).map_or(0.0, |(from, to)| to - from)
    }

    /// The differences between the caller's projectile and the reference.
    #[must_use]
    pub fn differences(&self) -> ShapeDifferences {
        self.differences
    }

    /// What the caller should know about these coefficients: differences
    /// outside the span of the comparison, and properties of the
    /// reference's nodes. A [`BorrowWarning::LargestNodeGap`] for each of
    /// the two coefficients is always present.
    #[must_use]
    pub fn warnings(&self) -> &[BorrowWarning] {
        &self.warnings
    }

    /// Whether no difference is outside the span of the comparison and the
    /// diameters agree: no `…OutsideStudy` warning and no
    /// [`BorrowWarning::DifferentDiameter`].
    ///
    /// It says that the comparison contains a pair of projectiles that
    /// differ at least as much in each of these dimensions taken singly.
    /// **It says nothing about accuracy.**
    #[must_use]
    pub fn within_study_span(&self) -> bool {
        !self.warnings.iter().any(BorrowWarning::is_outside_study)
    }

    /// `spin` with the borrowed lift force and overturning moment tables
    /// set, replacing any it had. Nothing else is changed: mass, diameter,
    /// moments of inertia, twist and every other table stay the caller's.
    #[must_use]
    pub fn apply_to(&self, spin: SpinProperties) -> SpinProperties {
        spin.with_overturning_moment(self.overturning_moment.clone())
            .with_lift_force(self.lift_force.clone())
    }

    /// The scatter of the reference's nodes as uncertainties of the two
    /// borrowed tables, from standard deviations of a single round that
    /// **the caller gives** (in the coefficients' units; there is no
    /// default). The pooled scatter of repeat shots
    /// ([`ReferenceProjectile::repeat_shot_scatter`]) is the obvious
    /// choice, with its few degrees of freedom in mind.
    ///
    /// The terms, in this order:
    ///
    /// - term 0: the scatter of the C_Mα nodes
    ///   ([`ReferenceProjectile::node_scatter_uncertainty`]): absolute,
    ///   independent from node to node, `moment_round_standard_deviation`/√n
    ///   at a node of n rounds;
    /// - one term for each C_Lα node of the reference, in increasing order
    ///   of Mach number, with one random deviate: the error
    ///   `lift_round_standard_deviation`/√n of that node, which changes the
    ///   borrowed C_Lα near the node and, through the normal force of the
    ///   transfer, the borrowed C_Mα by Δ times as much. The two changes
    ///   are tied to one another with the sign of Δ, as they are in the
    ///   transfer. Each term is the node's error at the node, falling
    ///   linearly to zero at the neighbouring nodes, so that together they
    ///   are errors independent from node to node and linear between the
    ///   nodes, like the table. With Δ = 0 the terms contain the lift force
    ///   only.
    ///
    /// What this does not contain: everything
    /// [`ReferenceProjectile::node_scatter_uncertainty`] lists (a node of
    /// one round has no scatter estimate of its own; only the random part;
    /// the bias of the caliber .50 nodes; the error of the straight lines);
    /// the scatter of the drag coefficient in the normal force (|Δ| times
    /// the scatter of the mean C_D of a node); and the difference of the
    /// two shapes. That the errors of C_Mα and C_Lα of the same rounds are
    /// independent of one another is assumed.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Core`] unless both numbers are finite and positive.
    pub fn node_scatter_uncertainties(
        &self,
        lift_round_standard_deviation: f64,
        moment_round_standard_deviation: f64,
    ) -> Result<CoefficientUncertainties, Error> {
        if !(lift_round_standard_deviation.is_finite() && lift_round_standard_deviation > 0.0) {
            return Err(Error::Core(openballistics::Error::InvalidParameter {
                parameter: "round standard deviation",
                value: lift_round_standard_deviation,
                expected: "a finite, positive number in the coefficient's units",
            }));
        }
        let mut terms = CoefficientUncertainties::new().with(
            CoefficientKind::OverturningMoment,
            self.reference.node_scatter_uncertainty(
                Coefficient::OverturningMoment,
                moment_round_standard_deviation,
            )?,
        );
        let delta = self.shift.calibers();
        for (index, &(_, count)) in self.lift_force_knots.iter().enumerate() {
            let error = standard_error_of_mean(lift_round_standard_deviation, count)?;
            let profile = |scale: f64| {
                let knots: Vec<(f64, f64)> = self
                    .lift_force_knots
                    .iter()
                    .enumerate()
                    .map(|(other, &(mach, _))| (mach, if other == index { scale } else { 0.0 }))
                    .collect();
                CoefficientUncertainty::absolute_profile(
                    MachProfile::knots(&knots),
                    MachCorrelation::Full,
                )
            };
            let lift = (CoefficientKind::LiftForce, profile(error));
            // A profile of zeros is not a term: without a shift the moment
            // does not depend on the lift force.
            #[allow(clippy::float_cmp)]
            let members = if delta == 0.0 {
                alloc::vec![lift]
            } else {
                alloc::vec![
                    lift,
                    (CoefficientKind::OverturningMoment, profile(delta * error)),
                ]
            };
            terms = terms.with_shared(&members);
        }
        Ok(terms)
    }

    /// The uncertainty of the borrowed overturning moment from an
    /// uncertain shift of the centre of gravity
    /// ([`shift_uncertainty`] with the reference's normal force table): an
    /// absolute term, fully correlated across Mach number, of
    /// `shift_standard_deviation_calibers` × C_Nα(M). The transfer is
    /// linear in the shift, so for a given C_Nα nothing is linearised.
    ///
    /// Together with
    /// [`node_scatter_uncertainties`](Self::node_scatter_uncertainties) it
    /// is not the whole effect. With errors δΔ of the shift and δC_Nα of
    /// the normal force, the error of the transferred moment is
    /// δΔ C_Nα + Δ δC_Nα + δΔ δC_Nα. The first term is this function's and
    /// the second is in the node scatter terms; the product is in neither.
    /// For independent errors of zero mean its variance is σ_Δ² σ_N²,
    /// which is (σ_N / C_Nα)² of the variance σ_Δ² C_Nα² of this
    /// function's term, whatever σ_Δ. With σ_N the pooled
    /// [repeat-shot scatter](ReferenceProjectile::repeat_shot_scatter) of
    /// C_Lα of a reference divided by √n at each of its lift force nodes
    /// (the scatter of the drag in C_Nα is left out, as it is in the node
    /// scatter terms),
    /// that ratio is at most 2.4 % (the single-round nodes of the 190
    /// Grain Sierra Matchking), 1.5 % for the APIT M20 and below 1 % for
    /// the other six references that have such a scatter; of the whole
    /// first-order variance it is a smaller share still.
    ///
    /// The standard deviation of the shift is the caller's, in calibres,
    /// with no default. It contains the error of the caller's own centre of
    /// gravity, which usually dominates (an error of 0.1 calibre changes
    /// C_Mα by about 0.1 C_Nα, which is roughly a tenth of C_Mα for the
    /// projectiles of this crate), and that of the reference's, which is
    /// printed to 0.01 calibre and combined with a length from a sketch.
    ///
    /// # Errors
    ///
    /// Returns [`Error::Core`] unless the number is finite and positive.
    pub fn shift_uncertainty(
        &self,
        shift_standard_deviation_calibers: f64,
    ) -> Result<CoefficientUncertainty, Error> {
        Ok(shift_uncertainty(
            &self.normal_force,
            shift_standard_deviation_calibers,
        )?)
    }
}

/// The neighbouring pair of nodes with the largest gap in Mach number:
/// their Mach numbers. `None` for fewer than two nodes.
fn largest_gap(nodes: &[CoefficientNode]) -> Option<(f64, f64)> {
    nodes
        .iter()
        .zip(nodes.iter().skip(1))
        .map(|(lower, upper)| (lower.mach(), upper.mach()))
        .reduce(|largest, gap| {
            if gap.1 - gap.0 > largest.1 - largest.0 {
                gap
            } else {
                largest
            }
        })
}

/// The nodes that a table over [`low`, `high`] rests on: from the last
/// node at or below `low` to the first at or above `high`.
fn resting_nodes(nodes: Vec<CoefficientNode>, low: f64, high: f64) -> Vec<CoefficientNode> {
    let first = nodes
        .iter()
        .rposition(|node| node.mach() <= low)
        .unwrap_or(0);
    let last = nodes
        .iter()
        .position(|node| node.mach() >= high)
        .unwrap_or(nodes.len().saturating_sub(1));
    nodes
        .into_iter()
        .enumerate()
        .filter(|&(index, _)| index >= first && index <= last)
        .map(|(_, node)| node)
        .collect()
}

/// `table` on [`low`, `high`], an interval inside its Mach range: the two
/// ends and its nodes between them, linear.
fn restricted(
    table: &CoefficientTable,
    low: f64,
    high: f64,
) -> Result<CoefficientTable, openballistics::Error> {
    let mut points = Vec::new();
    points.push((low, table.coefficient(low)?));
    points.extend(
        table
            .points()
            .filter(|&(mach, _)| mach > low && mach < high),
    );
    points.push((high, table.coefficient(high)?));
    CoefficientTable::with_interpolation(&points, Interpolation::Linear)
}

fn exceeds(difference: f64, span: f64) -> bool {
    difference.abs() > span + COMPARISON_SLACK
}

pub(crate) fn borrow(
    reference: ReferenceProjectile,
    own: &OwnProjectile,
) -> Result<BorrowedCoefficients, Error> {
    let moment = node::table(reference, Coefficient::OverturningMoment)?;
    let lift = node::table(reference, Coefficient::LiftForce)?;
    let normal_force = node::normal_force_table(reference)?;

    let physical = reference.physical_characteristics();
    let shape = reference.external_shape();
    let geometry = own.geometry();
    let reference_from_nose = physical.center_of_gravity_from_nose_calibers(&shape);
    let own_from_nose = own.center_of_gravity_from_nose_calibers();
    let shift =
        CenterOfGravityShift::between_positions_from_nose(reference_from_nose, own_from_nose)?;

    let name = reference.name();
    let overturning_moment =
        transfer_moment_coefficient(&moment, &normal_force, shift, Interpolation::Linear)?
            .marked_borrowed(name);
    // Offered for the caller's projectile, the reference's normal force is
    // borrowed like the two tables formed with it.
    let normal_force = normal_force.marked_borrowed(name);
    let (low, high) = overturning_moment.mach_range();
    let lift_force = restricted(&lift, low, high)?.marked_borrowed(name);

    let all_lift_nodes = node::nodes(reference, Coefficient::LiftForce)?;
    let lift_force_knots = all_lift_nodes
        .iter()
        .map(|node| (node.mach(), node.count()))
        .collect();
    let lift_force_nodes = resting_nodes(all_lift_nodes, low, high);
    let overturning_moment_nodes = resting_nodes(
        node::nodes(reference, Coefficient::OverturningMoment)?,
        low,
        high,
    );

    let own_angle = geometry.boattail_angle();
    let boattail_angle = match (own_angle, shape.boattail_angle_degrees()) {
        (Some(own_angle), Some(reference_degrees)) => {
            Some(Angle::from_degrees(own_angle.degrees() - reference_degrees))
        }
        _ => None,
    };
    let own_diameter = geometry.reference_diameter().meters();
    let reference_diameter = physical.reference_diameter().meters();
    let differences = ShapeDifferences {
        total_length: geometry.total_length() - shape.total_length_calibers(),
        nose_length: geometry.nose_length() - shape.nose_length_calibers(),
        boattail_length: geometry.boattail_length() - shape.boattail_length_calibers(),
        boattail_angle,
        meplat_diameter: shape
            .meplat_diameter_calibers()
            .map(|meplat| geometry.meplat_diameter() - meplat),
        ogive_radius: own
            .ogive_radius_calibers()
            .map(|radius| radius - shape.ogive_radius_calibers()),
        diameter_ratio: own_diameter / reference_diameter,
        center_of_gravity_shift: shift,
        own_center_of_gravity_from_nose: own_from_nose,
        reference_center_of_gravity_from_nose: reference_from_nose,
    };

    let mut warnings = Vec::new();
    if exceeds(differences.total_length, STUDY_SPAN_TOTAL_LENGTH_CALIBERS) {
        warnings.push(BorrowWarning::TotalLengthDifferenceOutsideStudy {
            difference: differences.total_length,
            study_span: STUDY_SPAN_TOTAL_LENGTH_CALIBERS,
        });
    }
    if exceeds(differences.nose_length, STUDY_SPAN_NOSE_LENGTH_CALIBERS) {
        warnings.push(BorrowWarning::NoseLengthDifferenceOutsideStudy {
            difference: differences.nose_length,
            study_span: STUDY_SPAN_NOSE_LENGTH_CALIBERS,
        });
    }
    if exceeds(
        differences.boattail_length,
        STUDY_SPAN_BOATTAIL_LENGTH_CALIBERS,
    ) {
        warnings.push(BorrowWarning::BoattailLengthDifferenceOutsideStudy {
            difference: differences.boattail_length,
            study_span: STUDY_SPAN_BOATTAIL_LENGTH_CALIBERS,
        });
    }
    if let Some(difference) = differences.boattail_angle {
        if exceeds(difference.degrees(), STUDY_SPAN_BOATTAIL_ANGLE_DEGREES) {
            warnings.push(BorrowWarning::BoattailAngleDifferenceOutsideStudy {
                difference,
                study_span: Angle::from_degrees(STUDY_SPAN_BOATTAIL_ANGLE_DEGREES),
            });
        }
    }
    if let Some(difference) = differences.meplat_diameter {
        if exceeds(difference, STUDY_SPAN_MEPLAT_DIAMETER_CALIBERS) {
            warnings.push(BorrowWarning::MeplatDifferenceOutsideStudy {
                difference,
                study_span: STUDY_SPAN_MEPLAT_DIAMETER_CALIBERS,
            });
        }
    }
    if let Some(difference) = differences.ogive_radius {
        if exceeds(difference, STUDY_SPAN_OGIVE_RADIUS_CALIBERS) {
            warnings.push(BorrowWarning::OgiveRadiusDifferenceOutsideStudy {
                difference,
                study_span: STUDY_SPAN_OGIVE_RADIUS_CALIBERS,
            });
        }
    }
    if exceeds(
        shift.calibers(),
        STUDY_SPAN_CENTER_OF_GRAVITY_SHIFT_CALIBERS,
    ) {
        warnings.push(BorrowWarning::CenterOfGravityShiftOutsideStudy {
            shift: shift.calibers(),
            study_span: STUDY_SPAN_CENTER_OF_GRAVITY_SHIFT_CALIBERS,
        });
    }
    if (own_diameter - reference_diameter).abs() > physical.reference_diameter_resolution().meters()
    {
        warnings.push(BorrowWarning::DifferentDiameter {
            ratio: differences.diameter_ratio,
        });
    }
    if own_angle.is_none() || shape.boattail_angle_degrees().is_none() {
        warnings.push(BorrowWarning::BoattailShapeNotComparable);
    }
    if [Coefficient::OverturningMoment, Coefficient::LiftForce]
        .into_iter()
        .any(|coefficient| {
            matches!(
                reference.yaw_reduction(coefficient),
                YawReduction::RangeValuesBelow { .. }
            )
        })
    {
        warnings.push(BorrowWarning::ReferenceNodesNotReducedToZeroYaw);
    }
    for (coefficient, nodes) in [
        (Coefficient::OverturningMoment, &overturning_moment_nodes),
        (Coefficient::LiftForce, &lift_force_nodes),
    ] {
        let count = nodes.iter().filter(|node| node.count() == 1).count();
        if count > 0 {
            warnings.push(BorrowWarning::SingleRoundNodes { coefficient, count });
        }
    }
    for (coefficient, nodes) in [
        (Coefficient::OverturningMoment, &overturning_moment_nodes),
        (Coefficient::LiftForce, &lift_force_nodes),
    ] {
        if let Some((from, to)) = largest_gap(nodes) {
            warnings.push(BorrowWarning::LargestNodeGap {
                coefficient,
                from,
                to,
            });
        }
    }

    Ok(BorrowedCoefficients {
        reference,
        shift,
        lift_force,
        overturning_moment,
        normal_force,
        lift_force_nodes,
        overturning_moment_nodes,
        lift_force_knots,
        differences,
        warnings,
    })
}
