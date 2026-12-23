// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Named empirical formulas: published fits that estimate a quantity from
//! a few easily measured numbers.
//!
//! **Experimental.** Every item of this module may change in a minor
//! release.
//!
//! The formulas here are **fits to data, not physical models**. Nothing
//! else in this library calls them: no trajectory, stability, truing or
//! uncertainty result depends on this module, and it acts only where a
//! caller invokes it. Where a projectile is described by
//! [`SpinProperties`](crate::stability::SpinProperties) with an
//! overturning moment table, the gyroscopic stability factor reported
//! along its trajectory, or by
//! [`linear_stability`](crate::stability::linear_stability), is the
//! physical result, and it is the one to use.
//!
//! # Miller's twist rule
//!
//! [`MillerStability`] estimates the gyroscopic stability factor at the
//! muzzle from the bullet's mass, diameter and length and the rifling
//! twist, or the twist that gives a chosen stability factor. Sources:
//!
//! - D. Miller, "A New Rule for Estimating Rifling Twist: An Aid to
//!   Choosing Bullets and Rifles", *Precision Shooting*, March 2005,
//!   pp. 43–48: the rule (eqs (A) to (D), derived as eqs (1) to (6)), the
//!   velocity correction (eqs (E) to (G), (7)) and the air density
//!   correction (eqs (H), (8)).
//! - D. Miller, "How Good Are Simple Rules For Estimating Rifling Twist",
//!   *Precision Shooting*, June 2009, pp. 48–52: the same rule (eqs (1),
//!   (2)) and its test against measurements (Tables I to IV).
//! - M. W. Courtney and D. G. Miller, "A Stability Formula for
//!   Plastic-Tipped Bullets", Part 1 (arXiv:1410.5340, Equation 2) and
//!   Part 2 (arXiv:1410.5737): the form for a bullet with a plastic tip.
//!
//! ## The formula
//!
//! With the mass m in grains, the diameter d in inches, the length
//! l = L/d and the twist t = T/d in calibres (T inches per turn),
//!
//! s = 30 m / (t² d³ l (1 + l²)) · f_v · f_a,
//!
//! f_v = (v/2800)^(1/3) with v the muzzle velocity in ft/s, and
//! f_a = ρ_std/ρ, the ratio of the reference air density to the actual
//! one. Solved for the twist, T = d √(30 m f_v f_a / (s d³ l (1 + l²))).
//!
//! For a bullet with a plastic tip (Courtney and Miller), the factor
//! (1 + l²) becomes (1 + l_m²), with l_m the length of the metal part of
//! the bullet in calibres; the other l stays the total length. With l_m
//! equal to l the two forms are the same.
//!
//! The constant 30 is not a pure number. Miller obtains it (2005,
//! eqs (1) to (5)) from the stability factor of the linear theory,
//! s = 8π A²/(ρ t² d⁵ C_Mα B), with two correlations over bullets measured
//! at the US Army Ballistic Research Laboratory: the moments of inertia as
//! B m d²/A² = 4.83 (1 + l²), and the overturning moment coefficient at
//! Mach 2.5 as C_Mα = 0.57 l. So 30 = 8π/(4.83 · 0.57 · ρ_std) with ρ_std
//! in grains per cubic inch: it contains the reference air density, and
//! the formula is evaluated here in the units above for that reason.
//! Inputs are converted with the exact factors of [`crate::units`].
//!
//! ## Reference conditions
//!
//! The constant holds at 2800 ft/s (Mach 2.5) and in the Army Standard
//! Metro atmosphere at sea level: 59 °F, 750 mm Hg and 78 % humidity, an
//! air density of 0.075126 lb/ft³ (Miller 2005). These are the defaults of
//! [`MillerStability`].
//!
//! Miller writes the air correction as the density ratio and then, by the
//! perfect gas law, as a ratio of absolute temperatures and pressures.
//! This implementation takes the air density itself, which is the first
//! of his forms; a density from any atmosphere of this library can be
//! given, humidity included. Courtney and Miller print the same correction
//! with a reference pressure of 29.92 in Hg (760 mm Hg), which is 1.33 %
//! above Miller's 750 mm Hg. One reference is used here for both forms,
//! Miller's, because the constant 30 was derived at it. A stability factor
//! computed with the 29.92 in Hg reference is 1.33 % higher, which is
//! less than the accuracy of the rule.
//!
//! ## What the result is
//!
//! The stability factor **at the muzzle**. It says nothing of the
//! stability farther along the trajectory, nor of dynamic stability.
//!
//! ## Accuracy and limits
//!
//! Miller states no range of validity. His test (2009, Tables I to IV)
//! compares the twist estimated for the measured stability factor with
//! the twist of the test barrel, for 40 cases of 14 bullets: the
//! difference has a standard deviation of 0.30 in, or 2.8 %, and 95 % of
//! the cases are within 5.2 %; the extremes are −7.4 % and +4.5 %. The
//! percentage error of a stability factor computed from a twist is about
//! double that of the twist (2009, p. 51), since s varies as 1/t².
//!
//! Those 40 cases span lengths of 3.14 to 5.48 calibres and velocities of
//! 1120 to 3696 ft/s (diameters 0.172 to 0.787 in). An estimate for a
//! bullet or a velocity outside them is still given, and is flagged:
//! see [`MillerEstimate::length_outside_tested_range`] and
//! [`MillerEstimate::velocity_outside_tested_range`].
//!
//! Known weaknesses, as the sources state them:
//!
//! - The rule is for solid and solid-core bullets. Plastic-tipped and
//!   hollow-base bullets may have larger errors (2009, p. 52). For
//!   plastic-tipped bullets the original form underestimates the
//!   stability; that is what the plastic-tip form corrects.
//! - The stability of open-tip match bullets with a large empty volume
//!   in the nose is underestimated too (E. R. Courtney and M. W.
//!   Courtney, "Gyroscopic Stability of Open Tipped Match Style Rifle
//!   Bullets", arXiv:1401.4187, abstract), and so is that of bullets
//!   whose core is much less dense than the jacket, by either form
//!   (Courtney and Miller, Part 2).
//! - The velocity correction is, in its author's words, very crude. It
//!   stands for the rise of the overturning moment coefficient toward the
//!   speed of sound. Below 1120 ft/s the value for 1120 ft/s is used, as
//!   Miller prescribes: the rule has no subsonic model. Above 3600 ft/s
//!   it may ask for a faster twist than needed (2009, p. 52).
//! - The plastic-tip form was tested on three bullets, of 40, 53 and
//!   60 gr (Courtney and Miller, Part 2, whose figures are for a 12 in
//!   twist): the 60 gr bullet by the loss of ballistic coefficient as the
//!   velocity was lowered and by tumbling, the other two by tumbling
//!   alone. The paper states no numerical accuracy for it.
//!
//! # Example
//!
//! ```
//! use openballistics::empirical::MillerStability;
//! use openballistics::stability::Twist;
//! use openballistics::units::{Length, Mass};
//!
//! // A 168 gr, .308 bullet 1.226 in long in a 12 in twist, at the
//! // reference velocity and air density.
//! let rule = MillerStability::new(
//!     Mass::from_grains(168.0),
//!     Length::from_inches(0.308),
//!     Length::from_inches(1.226),
//!     Twist::right_hand(Length::from_inches(12.0))?,
//! )?;
//! let estimate = rule.stability_factor()?;
//! assert!(estimate.value() > 1.6 && estimate.value() < 1.8);
//! assert!(!estimate.length_outside_tested_range());
//!
//! // The twist that would give a stability factor of 2.
//! let twist = rule.twist_for(2.0)?;
//! assert!(twist.twist().length().inches() < 12.0);
//! # Ok::<(), openballistics::Error>(())
//! ```

use crate::Error;
use crate::stability::Twist;
use crate::units::{Density, Length, Mass, Velocity};

/// The constant of Miller's rule, for a mass in grains, a diameter in
/// inches and length and twist in calibres. D. Miller, "A New Rule for
/// Estimating Rifling Twist", *Precision Shooting*, March 2005, eqs (A)
/// to (C), and eqs (5), (6) where it is printed as 30.0. It contains the
/// reference air density (see the module documentation).
const MILLER_CONSTANT: f64 = 30.0;

/// The velocity at which the constant holds, ft/s (Mach 2.5). Miller 2005,
/// eq (E), (7); Miller 2009, eq (2). The exponent of the velocity
/// correction, 1/3, is in the same equations and is applied as a cube
/// root.
const REFERENCE_VELOCITY_FT_PER_S: f64 = 2800.0;

/// The velocity below which the velocity correction keeps its value,
/// ft/s. Miller 2005, eqs (F), (G); Miller 2009, p. 49. A fixed number in
/// the source, not the local speed of sound.
const SONIC_FLOOR_FT_PER_S: f64 = 1120.0;

/// The air density at which the constant holds, lb/ft³ (Army Standard
/// Metro at sea level). Miller 2005, section IV, where it is used to
/// obtain eq (5).
const REFERENCE_AIR_DENSITY_LB_PER_FT3: f64 = 0.075_126;

/// The shortest and longest bullets of Miller's test, calibres. Miller,
/// "How Good Are Simple Rules For Estimating Rifling Twist", *Precision
/// Shooting*, June 2009, Table I (p. 49), column `l`.
/// The lower one is the printed length of a bullet, 3.14 calibres, not an
/// approximation of π.
#[allow(clippy::approx_constant)]
const TESTED_LENGTH_CALIBERS: (f64, f64) = (3.14, 5.48);

/// The lowest and highest velocities of Miller's test, ft/s. Miller 2009,
/// Table I (p. 49), column `v exp`.
const TESTED_VELOCITY_FT_PER_S: (f64, f64) = (1120.0, 3696.0);

/// Relative slack on the ends of the tested ranges. It covers the
/// rounding of a quotient of two converted lengths, or of a converted
/// velocity, which is of the order of 1e-16 relative, and nothing else:
/// without it a bullet entered as 5.48 × 0.224 in over 0.224 in comes out
/// at 5.480000000000001 calibres and would be reported outside a range
/// it is the end of. It is not a widening of the ranges: a value 1e-9
/// beyond an end is outside.
const RANGE_END_ROUNDING: f64 = 1e-12;

/// Whether `value` is within `[low, high]`, to the rounding allowed by
/// [`RANGE_END_ROUNDING`].
fn within(value: f64, low: f64, high: f64) -> bool {
    value >= low * (1.0 - RANGE_END_ROUNDING) && value <= high * (1.0 + RANGE_END_ROUNDING)
}

fn invalid(parameter: &'static str, value: f64, expected: &'static str) -> Error {
    Error::InvalidParameter {
        parameter,
        value,
        expected,
    }
}

fn check_positive(
    parameter: &'static str,
    value: f64,
    expected: &'static str,
) -> Result<(), Error> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(invalid(parameter, value, expected))
    }
}

/// Miller's empirical rule for the gyroscopic stability factor at the
/// muzzle and for the rifling twist, with the Courtney–Miller form for
/// plastic-tipped bullets.
///
/// **Experimental.** An empirical fit, not a physical model; see the
/// [module documentation](self) for the formula, its sources, its stated
/// accuracy and its limits.
///
/// The muzzle velocity and the air density default to the reference
/// conditions of the rule: 2800 ft/s and 0.075126 lb/ft³.
///
/// ```
/// use openballistics::empirical::MillerStability;
/// use openballistics::stability::Twist;
/// use openballistics::units::{Density, Length, Mass, Velocity};
///
/// // A 53 gr plastic-tipped .224 bullet, 0.829 in long of which 0.688 in
/// // is metal, in a 12 in twist at 3200 ft/s in cold, dense air.
/// let rule = MillerStability::new(
///     Mass::from_grains(53.0),
///     Length::from_inches(0.224),
///     Length::from_inches(0.829),
///     Twist::right_hand(Length::from_inches(12.0))?,
/// )?
/// .with_metal_length(Length::from_inches(0.688))?
/// .with_muzzle_velocity(Velocity::from_feet_per_second(3200.0))?
/// .with_air_density(Density::from_kilograms_per_cubic_meter(1.35))?;
/// let estimate = rule.stability_factor()?;
/// assert!(estimate.plastic_tip_form());
/// assert!(estimate.value() > 1.0);
/// # Ok::<(), openballistics::Error>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "MillerStabilityData", into = "MillerStabilityData")
)]
#[non_exhaustive]
pub struct MillerStability {
    mass: Mass,
    diameter: Length,
    length: Length,
    twist: Twist,
    metal_length: Option<Length>,
    muzzle_velocity: Option<Velocity>,
    air_density: Option<Density>,
}

impl MillerStability {
    /// The rule for a bullet and a twist, at the reference velocity and
    /// air density.
    ///
    /// - `mass`: the bullet's mass.
    /// - `diameter`: the bullet's diameter.
    /// - `length`: the bullet's total length, tip included.
    /// - `twist`: the rifling twist. Its direction does not enter the
    ///   stability factor; [`Self::twist_for`] returns a twist of the same
    ///   direction.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the mass, the diameter
    /// and the length are finite and positive.
    pub fn new(mass: Mass, diameter: Length, length: Length, twist: Twist) -> Result<Self, Error> {
        check_positive(
            "mass",
            mass.kilograms(),
            "a finite, positive bullet mass (kg)",
        )?;
        check_positive(
            "diameter",
            diameter.meters(),
            "a finite, positive bullet diameter (m)",
        )?;
        check_positive(
            "length",
            length.meters(),
            "a finite, positive bullet length (m)",
        )?;
        Ok(Self {
            mass,
            diameter,
            length,
            twist,
            metal_length: None,
            muzzle_velocity: None,
            air_density: None,
        })
    }

    /// Uses the form for plastic-tipped bullets (Courtney and Miller,
    /// arXiv:1410.5340, Equation 2), with the length of the metal part of
    /// the bullet, that is the total length less the part of the tip that
    /// projects from the metal.
    ///
    /// A metal length equal to the total length gives the original rule
    /// exactly.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the metal length is
    /// finite, positive and at most the total length.
    pub fn with_metal_length(mut self, metal_length: Length) -> Result<Self, Error> {
        let value = metal_length.meters();
        if !(value.is_finite() && value > 0.0 && value <= self.length.meters()) {
            return Err(invalid(
                "metal length",
                value,
                "a finite, positive length of the metal part, at most the total length (m)",
            ));
        }
        self.metal_length = Some(metal_length);
        Ok(self)
    }

    /// Sets the muzzle velocity, for the velocity correction
    /// (v / 2800 ft/s)^(1/3) (Miller 2005, eq (E)). Below 1120 ft/s the
    /// correction keeps its value for 1120 ft/s (eq (F)).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the velocity is finite
    /// and positive.
    pub fn with_muzzle_velocity(mut self, muzzle_velocity: Velocity) -> Result<Self, Error> {
        check_positive(
            "muzzle velocity",
            muzzle_velocity.meters_per_second(),
            "a finite, positive muzzle velocity (m/s)",
        )?;
        self.muzzle_velocity = Some(muzzle_velocity);
        Ok(self)
    }

    /// Sets the air density at the muzzle, for the air correction
    /// ρ_std/ρ (Miller 2005, eq (H), first form) with ρ_std =
    /// [`Self::reference_air_density`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the density is finite
    /// and positive.
    pub fn with_air_density(mut self, air_density: Density) -> Result<Self, Error> {
        check_positive(
            "air density",
            air_density.kilograms_per_cubic_meter(),
            "a finite, positive air density (kg/m³)",
        )?;
        self.air_density = Some(air_density);
        Ok(self)
    }

    /// The muzzle velocity at which the rule's constant holds: 2800 ft/s
    /// (Miller 2005, eq (E)).
    #[must_use]
    pub fn reference_muzzle_velocity() -> Velocity {
        Velocity::from_feet_per_second(REFERENCE_VELOCITY_FT_PER_S)
    }

    /// The air density at which the rule's constant holds:
    /// 0.075126 lb/ft³, the Army Standard Metro atmosphere at sea level
    /// (Miller 2005, section IV).
    #[must_use]
    pub fn reference_air_density() -> Density {
        Density::from_pounds_per_cubic_foot(REFERENCE_AIR_DENSITY_LB_PER_FT3)
    }

    /// The bullet's mass.
    #[must_use]
    pub fn mass(&self) -> Mass {
        self.mass
    }

    /// The bullet's diameter.
    #[must_use]
    pub fn diameter(&self) -> Length {
        self.diameter
    }

    /// The bullet's total length.
    #[must_use]
    pub fn length(&self) -> Length {
        self.length
    }

    /// The rifling twist.
    #[must_use]
    pub fn twist(&self) -> Twist {
        self.twist
    }

    /// The length of the metal part, if the plastic-tip form is used.
    #[must_use]
    pub fn metal_length(&self) -> Option<Length> {
        self.metal_length
    }

    /// The muzzle velocity: the one set, or the reference velocity.
    #[must_use]
    pub fn muzzle_velocity(&self) -> Velocity {
        self.muzzle_velocity
            .unwrap_or_else(Self::reference_muzzle_velocity)
    }

    /// The air density: the one set, or the reference density.
    #[must_use]
    pub fn air_density(&self) -> Density {
        self.air_density.unwrap_or_else(Self::reference_air_density)
    }

    /// The estimated gyroscopic stability factor at the muzzle (Miller
    /// 2005, eq (B) with the corrections of eqs (F) and (H); Courtney and
    /// Miller, Equation 2, if a metal length is set).
    ///
    /// The estimate carries flags that say whether the bullet's length or
    /// the velocity is outside the range of the cases the rule was tested
    /// on; it is given either way.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the inputs are so extreme
    /// that the result is not a finite, positive number.
    pub fn stability_factor(&self) -> Result<MillerEstimate, Error> {
        let calibers_per_turn = self.twist.length().meters() / self.diameter.meters();
        let value = self.twist_squared_times_stability() / (calibers_per_turn * calibers_per_turn);
        check_positive(
            "stability factor",
            value,
            "inputs for which the estimated stability factor is finite and positive",
        )?;
        Ok(MillerEstimate {
            value,
            limits: self.limits(),
        })
    }

    /// The estimated twist that gives the bullet a chosen stability
    /// factor at the muzzle, with the same velocity and air density
    /// (Miller 2005, eq (C) with the corrections of eqs (G) and (H);
    /// Miller 2009, eq (1)). The configured twist enters only through its
    /// direction, which the result keeps.
    ///
    /// The estimate carries the same flags as [`Self::stability_factor`].
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the stability factor is
    /// finite and positive, or, naming the estimated twist, if the inputs
    /// are so extreme that it is not a finite, positive length.
    pub fn twist_for(&self, stability_factor: f64) -> Result<MillerTwistEstimate, Error> {
        check_positive(
            "stability factor",
            stability_factor,
            "a finite, positive gyroscopic stability factor",
        )?;
        // t² = 30 m f_v f_a / (s d³ l (1 + l_m²)), and T = t d.
        let calibers_per_turn = libm::sqrt(self.twist_squared_times_stability() / stability_factor);
        let length = Length::from_inches(calibers_per_turn * self.diameter.inches());
        // Checked here so that the error names the result, not the
        // configured twist, which is a valid input.
        check_positive(
            "estimated twist",
            length.meters(),
            "inputs for which the estimated twist is a finite, positive length (m)",
        )?;
        let twist = if self.twist.is_right_hand() {
            Twist::right_hand(length)?
        } else {
            Twist::left_hand(length)?
        };
        Ok(MillerTwistEstimate {
            twist,
            limits: self.limits(),
        })
    }

    /// The product s t² = 30 m f_v f_a / (d³ l (1 + l_m²)), with t in
    /// calibres per turn: Miller 2005, eq (A), times the velocity and air
    /// corrections, which multiply s and t² alike (eqs (F) to (H)).
    ///
    /// Evaluated in the units of the formula: grains and inches. A plain
    /// product and quotient of positive numbers, with no cancellation; its
    /// rounding error is a few units of the last place of an `f64`.
    fn twist_squared_times_stability(&self) -> f64 {
        let mass = self.mass.grains();
        let diameter = self.diameter.inches();
        // Lengths in calibres are ratios, the same in any unit.
        let length = self.length.meters() / self.diameter.meters();
        let metal_length = match self.metal_length {
            Some(metal) => metal.meters() / self.diameter.meters(),
            None => length,
        };
        MILLER_CONSTANT * mass
            / (diameter * diameter * diameter * length * (1.0 + metal_length * metal_length))
            * self.velocity_correction()
            * self.air_correction()
    }

    /// f_v = (v/2800)^(1/3), with the value for 1120 ft/s below it
    /// (Miller 2005, eqs (E), (F)). Exactly 1 if no velocity is set.
    fn velocity_correction(&self) -> f64 {
        let Some(velocity) = self.muzzle_velocity else {
            return 1.0;
        };
        let floor = Velocity::from_feet_per_second(SONIC_FLOOR_FT_PER_S);
        let feet_per_second = if velocity.meters_per_second() < floor.meters_per_second() {
            SONIC_FLOOR_FT_PER_S
        } else {
            velocity.feet_per_second()
        };
        libm::cbrt(feet_per_second / REFERENCE_VELOCITY_FT_PER_S)
    }

    /// f_a = ρ_std/ρ (Miller 2005, eq (H), first form). Exactly 1 if no
    /// density is set.
    fn air_correction(&self) -> f64 {
        match self.air_density {
            Some(density) => {
                Self::reference_air_density().kilograms_per_cubic_meter()
                    / density.kilograms_per_cubic_meter()
            }
            None => 1.0,
        }
    }

    fn limits(&self) -> Limits {
        // The total length: it is the lengths of whole bullets that
        // Miller's Table I lists.
        let length = self.length.meters() / self.diameter.meters();
        let (shortest, longest) = TESTED_LENGTH_CALIBERS;
        let velocity_outside = match self.muzzle_velocity {
            Some(velocity) => {
                let (lowest, highest) = TESTED_VELOCITY_FT_PER_S;
                !within(
                    velocity.meters_per_second(),
                    Velocity::from_feet_per_second(lowest).meters_per_second(),
                    Velocity::from_feet_per_second(highest).meters_per_second(),
                )
            }
            // The reference velocity is inside the tested range.
            None => false,
        };
        Limits {
            length_outside_tested_range: !within(length, shortest, longest),
            velocity_outside_tested_range: velocity_outside,
            plastic_tip_form: self.metal_length.is_some(),
        }
    }
}

/// Serialized form of a [`MillerStability`]; validated on deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct MillerStabilityData {
    mass: Mass,
    diameter: Length,
    length: Length,
    twist: Twist,
    #[serde(default)]
    metal_length: Option<Length>,
    #[serde(default)]
    muzzle_velocity: Option<Velocity>,
    #[serde(default)]
    air_density: Option<Density>,
}

#[cfg(feature = "serde")]
impl TryFrom<MillerStabilityData> for MillerStability {
    type Error = Error;
    fn try_from(data: MillerStabilityData) -> Result<Self, Error> {
        let mut rule = Self::new(data.mass, data.diameter, data.length, data.twist)?;
        if let Some(metal_length) = data.metal_length {
            rule = rule.with_metal_length(metal_length)?;
        }
        if let Some(muzzle_velocity) = data.muzzle_velocity {
            rule = rule.with_muzzle_velocity(muzzle_velocity)?;
        }
        if let Some(air_density) = data.air_density {
            rule = rule.with_air_density(air_density)?;
        }
        Ok(rule)
    }
}

#[cfg(feature = "serde")]
impl From<MillerStability> for MillerStabilityData {
    fn from(rule: MillerStability) -> Self {
        Self {
            mass: rule.mass,
            diameter: rule.diameter,
            length: rule.length,
            twist: rule.twist,
            metal_length: rule.metal_length,
            muzzle_velocity: rule.muzzle_velocity,
            air_density: rule.air_density,
        }
    }
}

/// Where an estimate stands against the cases Miller's rule was tested
/// on, and which form produced it.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
struct Limits {
    length_outside_tested_range: bool,
    velocity_outside_tested_range: bool,
    plastic_tip_form: bool,
}

/// A gyroscopic stability factor at the muzzle estimated by
/// [`MillerStability::stability_factor`], with flags on its standing.
///
/// **Experimental.** An empirical estimate: by the test of its author the
/// percentage error of the stability factor is about twice that of the
/// twist, whose standard deviation over 40 cases is 2.8 % (see the
/// [module documentation](self)).
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct MillerEstimate {
    value: f64,
    #[cfg_attr(feature = "serde", serde(flatten))]
    limits: Limits,
}

impl MillerEstimate {
    /// The estimated gyroscopic stability factor at the muzzle
    /// (dimensionless).
    #[must_use]
    pub fn value(&self) -> f64 {
        self.value
    }

    /// Whether the bullet's total length is outside the lengths of the
    /// cases the rule was tested on, 3.14 to 5.48 calibres (Miller 2009,
    /// Table I). The ends are inside, to within the rounding of the
    /// quotient of length and diameter (1e-12 relative).
    #[must_use]
    pub fn length_outside_tested_range(&self) -> bool {
        self.limits.length_outside_tested_range
    }

    /// Whether the muzzle velocity is outside the velocities of the cases
    /// the rule was tested on, 1120 to 3696 ft/s (Miller 2009, Table I).
    /// The ends are inside, to within rounding (1e-12 relative). Below
    /// 1120 ft/s the velocity correction is that of 1120 ft/s.
    #[must_use]
    pub fn velocity_outside_tested_range(&self) -> bool {
        self.limits.velocity_outside_tested_range
    }

    /// Whether the form for plastic-tipped bullets was used (a metal
    /// length was set).
    #[must_use]
    pub fn plastic_tip_form(&self) -> bool {
        self.limits.plastic_tip_form
    }
}

/// A rifling twist estimated by [`MillerStability::twist_for`], with flags
/// on its standing.
///
/// **Experimental.** An empirical estimate: by the test of its author the
/// estimated twist differs from the measured one with a standard
/// deviation of 2.8 % over 40 cases, 95 % of them within 5.2 % (see the
/// [module documentation](self)).
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct MillerTwistEstimate {
    twist: Twist,
    #[cfg_attr(feature = "serde", serde(flatten))]
    limits: Limits,
}

impl MillerTwistEstimate {
    /// The estimated twist, in the direction of the configured twist.
    #[must_use]
    pub fn twist(&self) -> Twist {
        self.twist
    }

    /// Whether the bullet's total length is outside the lengths of the
    /// cases the rule was tested on, 3.14 to 5.48 calibres (Miller 2009,
    /// Table I). The ends are inside, to within the rounding of the
    /// quotient of length and diameter (1e-12 relative).
    #[must_use]
    pub fn length_outside_tested_range(&self) -> bool {
        self.limits.length_outside_tested_range
    }

    /// Whether the muzzle velocity is outside the velocities of the cases
    /// the rule was tested on, 1120 to 3696 ft/s (Miller 2009, Table I).
    /// The ends are inside, to within rounding (1e-12 relative). Below
    /// 1120 ft/s the velocity correction is that of 1120 ft/s.
    #[must_use]
    pub fn velocity_outside_tested_range(&self) -> bool {
        self.limits.velocity_outside_tested_range
    }

    /// Whether the form for plastic-tipped bullets was used (a metal
    /// length was set).
    #[must_use]
    pub fn plastic_tip_form(&self) -> bool {
        self.limits.plastic_tip_form
    }
}
