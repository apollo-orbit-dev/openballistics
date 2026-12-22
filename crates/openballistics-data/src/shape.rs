// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! The dimensions that the reports' sketches give for the outside of each
//! projectile.

use openballistics::units::Angle;

use crate::round::Printed;
use crate::tables::SketchRow;

/// The dimensions of a projectile's exterior as its report's dimensioned
/// sketch gives them, in calibres (reference diameters): BRL-MR-3733
/// Figures 3 to 5 (pp. 11–13), BRL-MR-3810 Figure 4 (p. 11) and BRL-MR-3476
/// Figures 2 and 3 (pp. 20–21).
///
/// These are six numbers of a drawing, not a profile. The sketches also
/// show what is not kept here: cannelures and knurled bands, the rounded
/// corner of the base of the caliber .50 projectiles, and the position of
/// the centre of the ogive arc (which the sketches do not dimension, so
/// that whether an ogive is tangent or secant cannot be read from these
/// numbers alone). The tips are drawn rounded.
///
/// BRL-MR-3810 gives one sketch for its three caliber .50 projectiles and
/// states that they share one exterior contour; all of them return it.
///
/// For the 5.56 mm projectiles the sketches dimension two lengths from the
/// tip without naming them. The nose length here is the longer one, to
/// whose witness line the leader of the ogive radius is tied; the shorter
/// one ends at the forward edge of the cannelure and is not kept. The
/// sketches of the two tracers show a short rounded boattail and give no
/// angle for it, and those of all four give no meplat diameter.
///
/// **Experimental.**
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExternalShape {
    figure: u8,
    page: u8,
    total_length: Printed,
    nose_length: Printed,
    ogive_radius: Printed,
    meplat_diameter: Option<Printed>,
    boattail_length: Printed,
    /// Degrees and minutes of arc, as printed.
    boattail_angle: Option<(u8, u8)>,
}

impl ExternalShape {
    pub(crate) fn from_row(row: &SketchRow) -> Self {
        Self {
            figure: row.figure,
            page: row.page,
            total_length: Printed::new(row.total_length),
            nose_length: Printed::new(row.nose_length),
            ogive_radius: Printed::new(row.ogive_radius),
            meplat_diameter: row.meplat_diameter.map(Printed::new),
            boattail_length: Printed::new(row.boattail_length),
            boattail_angle: row.boattail_angle,
        }
    }

    /// The printed total length: `(digits, decimals)`.
    pub(crate) fn total_length_number(&self) -> crate::tables::Number {
        self.total_length.number()
    }

    /// The number of the figure of the report that holds the sketch.
    #[must_use]
    pub fn figure(&self) -> u8 {
        self.figure
    }

    /// The printed page of the report that holds the sketch.
    #[must_use]
    pub fn page(&self) -> u8 {
        self.page
    }

    /// The total length, base to tip, in calibres.
    #[must_use]
    pub fn total_length_calibers(&self) -> f64 {
        self.total_length.value()
    }

    /// The length of the nose (ogive), from the tip, in calibres.
    #[must_use]
    pub fn nose_length_calibers(&self) -> f64 {
        self.nose_length.value()
    }

    /// The radius of the ogive arc, in calibres.
    #[must_use]
    pub fn ogive_radius_calibers(&self) -> f64 {
        self.ogive_radius.value()
    }

    /// The diameter of the meplat in calibres, or `None` where the sketch
    /// gives none (the 5.56 mm projectiles).
    #[must_use]
    pub fn meplat_diameter_calibers(&self) -> Option<f64> {
        self.meplat_diameter.map(|printed| printed.value())
    }

    /// The length of the boattail in calibres.
    #[must_use]
    pub fn boattail_length_calibers(&self) -> f64 {
        self.boattail_length.value()
    }

    /// The angle of the conical boattail (between the cylinder and the
    /// boattail surface; printed in degrees and minutes of arc), or `None`
    /// where the sketch shows a rounded boattail without an angle (the
    /// 5.56 mm tracers).
    #[must_use]
    pub fn boattail_angle(&self) -> Option<Angle> {
        self.boattail_angle
            .map(|(degrees, minutes)| Angle::from_degrees(Self::degrees(degrees, minutes)))
    }

    /// The boattail angle in degrees, exactly as printed.
    pub(crate) fn boattail_angle_degrees(&self) -> Option<f64> {
        self.boattail_angle
            .map(|(degrees, minutes)| Self::degrees(degrees, minutes))
    }

    /// Whole degrees plus sixtieths. The printed minutes are 0, 30 and 45,
    /// so the value is exact.
    fn degrees(degrees: u8, minutes: u8) -> f64 {
        f64::from(degrees) + f64::from(minutes) / 60.0
    }
}

#[cfg(feature = "serde")]
impl serde::Serialize for ExternalShape {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        use serde::ser::SerializeStruct;
        let mut state = serializer.serialize_struct("ExternalShape", 8)?;
        state.serialize_field("figure", &self.figure)?;
        state.serialize_field("page", &self.page)?;
        state.serialize_field("total_length_calibers", &self.total_length_calibers())?;
        state.serialize_field("nose_length_calibers", &self.nose_length_calibers())?;
        state.serialize_field("ogive_radius_calibers", &self.ogive_radius_calibers())?;
        state.serialize_field("meplat_diameter_calibers", &self.meplat_diameter_calibers())?;
        state.serialize_field("boattail_length_calibers", &self.boattail_length_calibers())?;
        state.serialize_field(
            "boattail_angle",
            &self.boattail_angle().map(|angle| angle.radians()),
        )?;
        state.end()
    }
}
