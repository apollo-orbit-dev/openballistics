// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Input objects as received from JavaScript, and their conversion to the
//! core library's types. Every number is in SI units: metres, seconds,
//! kilograms, radians, kelvin, pascals, m/s, kg/m³ and kg/m².
//!
//! Optional fields that are absent leave the core library's own default in
//! place; nothing here supplies a default of its own except zero for
//! omitted wind components and zero-offset components.

use alloc::format;
use alloc::string::String;
use alloc::vec::Vec;

use openballistics::atmosphere::{
    ArmyStandardMetro, Humidity, SiteAtmosphere, SiteConditions, StandardAtmosphere,
    UniformAtmosphere,
};
use openballistics::drag::{
    ConstantDrag, DragTable, G1Drag, G2Drag, G5Drag, G6Drag, G7Drag, G8Drag, IngallsDrag,
    Interpolation, SmallSphereDrag,
};
use openballistics::effects::{EarthRotation, MuzzleConditions};
use openballistics::empirical::MillerStability;
use openballistics::estimation::moore72::{Moore72Coefficient, Moore72Geometry};
use openballistics::estimation::spin73::{Spin73Coefficient, Spin73Geometry};
use openballistics::estimation::{Body, BoundaryLayer, Curvature, Profile, ProjectileGeometry};
use openballistics::gravity::NormalGravity;
use openballistics::stability::{
    AerodynamicCoefficients, CoefficientOrigin, CoefficientTable, EstimationMethod, SpinProperties,
    StabilityParameters, Twist, YawCoefficientTable,
};
use openballistics::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, HeightProfileWind, Integrator, Model, MuzzleVelocity,
    Projectile, RangeSegmentedWind, Shot, SixDofLaunch, Wind, YawOfRepose, ZeroOffset,
};
use openballistics::units::{
    Acceleration, Angle, AngularVelocity, ArealDensity, Density, Length, Mass, MomentOfInertia,
    Pressure, Temperature, TemperatureSensitivity, Time, Velocity,
};
use serde::{Deserialize, Serialize};

use crate::error::BindingError;
use crate::models::{AnyAtmosphere, AnyDrag, AnyWind};

/// The concrete shot type built from a [`ShotInput`].
pub type AnyShot = Shot<AnyDrag, AnyAtmosphere, AnyWind>;

fn invalid(message: impl Into<String>) -> BindingError {
    BindingError::InvalidInput(message.into())
}

/// Interpolation of a drag table.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum InterpolationInput {
    /// Shape-preserving piecewise cubic (the core default).
    #[default]
    MonotoneCubic,
    /// Straight lines between points.
    Linear,
}

/// A drag model.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum DragInput {
    /// A drag table of `[mach, dragCoefficient]` points.
    Table {
        /// The points.
        points: Vec<(f64, f64)>,
        /// The interpolation method.
        #[serde(default)]
        interpolation: InterpolationInput,
    },
    /// A constant drag coefficient.
    Constant {
        /// The drag coefficient.
        drag_coefficient: f64,
    },
    /// The G1 standard drag function.
    G1,
    /// The G2 standard drag function.
    G2,
    /// The G5 standard drag function.
    G5,
    /// The G6 standard drag function.
    G6,
    /// The G7 standard drag function.
    G7,
    /// The G8 standard drag function.
    G8,
    /// The Ingalls drag function.
    Ingalls,
    /// Miller's small-sphere drag function.
    SmallSphere,
}

impl InterpolationInput {
    /// The core interpolation method.
    #[must_use]
    pub fn build(self) -> Interpolation {
        match self {
            Self::MonotoneCubic => Interpolation::MonotoneCubic,
            Self::Linear => Interpolation::Linear,
        }
    }
}

impl DragInput {
    /// Builds the core drag model.
    ///
    /// # Errors
    ///
    /// Any error of the core constructors.
    pub fn build(&self) -> Result<AnyDrag, BindingError> {
        Ok(match self {
            Self::Table {
                points,
                interpolation,
            } => AnyDrag::Table(DragTable::with_interpolation(
                points,
                interpolation.build(),
            )?),
            Self::Constant { drag_coefficient } => {
                AnyDrag::Constant(ConstantDrag::new(*drag_coefficient)?)
            }
            Self::G1 => AnyDrag::G1(G1Drag::new()),
            Self::G2 => AnyDrag::G2(G2Drag::new()),
            Self::G5 => AnyDrag::G5(G5Drag::new()),
            Self::G6 => AnyDrag::G6(G6Drag::new()),
            Self::G7 => AnyDrag::G7(G7Drag::new()),
            Self::G8 => AnyDrag::G8(G8Drag::new()),
            Self::Ingalls => AnyDrag::Ingalls(IngallsDrag::new()),
            Self::SmallSphere => AnyDrag::SmallSphere(SmallSphereDrag::new()),
        })
    }
}

/// A ballistic coefficient: exactly one of `value` (kg/m²) or `bands`
/// (`[lowerSpeed (m/s), value (kg/m²)]` pairs).
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct BallisticCoefficientInput {
    /// A single value, kg/m².
    #[serde(default)]
    pub value: Option<f64>,
    /// Velocity bands.
    #[serde(default)]
    pub bands: Option<Vec<(f64, f64)>>,
}

impl BallisticCoefficientInput {
    /// Builds the core ballistic coefficient.
    ///
    /// # Errors
    ///
    /// [`BindingError::InvalidInput`] unless exactly one of the fields is
    /// given, and any error of the core constructors.
    pub fn build(&self) -> Result<BallisticCoefficient, BindingError> {
        match (&self.value, &self.bands) {
            (Some(v), None) => Ok(BallisticCoefficient::new(
                ArealDensity::from_kilograms_per_square_meter(*v),
            )?),
            (None, Some(bands)) => {
                let bands: Vec<(Velocity, ArealDensity)> = bands
                    .iter()
                    .map(|&(s, c)| {
                        (
                            Velocity::from_meters_per_second(s),
                            ArealDensity::from_kilograms_per_square_meter(c),
                        )
                    })
                    .collect();
                Ok(BallisticCoefficient::banded(&bands)?)
            }
            _ => Err(invalid(
                "ballisticCoefficient needs exactly one of `value` or `bands`",
            )),
        }
    }
}

/// The estimation method of an estimated coefficient table.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum EstimationMethodValue {
    /// The SPIN-73 estimator.
    Spin73,
    /// The Moore 1972 estimator.
    Moore72,
}

/// Where the numbers of a coefficient table come from. The same object is
/// part of a table given as input and of a table returned.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum OriginValue {
    /// The caller's numbers.
    Given {},
    /// The estimate of a method of the library.
    Estimated {
        /// The method.
        method: EstimationMethodValue,
    },
    /// Measured on another projectile and taken over.
    Borrowed {
        /// The name of that projectile.
        reference: String,
    },
}

impl OriginValue {
    /// The object for a core origin.
    ///
    /// # Errors
    ///
    /// [`BindingError::Unsupported`] for an origin or a method added to
    /// the core after this binding was written.
    pub fn from_core(origin: &CoefficientOrigin) -> Result<Self, BindingError> {
        Ok(match origin {
            CoefficientOrigin::Given => Self::Given {},
            CoefficientOrigin::Estimated { method } => Self::Estimated {
                method: match method {
                    EstimationMethod::Spin73 => EstimationMethodValue::Spin73,
                    EstimationMethod::Moore72 => EstimationMethodValue::Moore72,
                    _ => return Err(BindingError::Unsupported("estimation method")),
                },
            },
            CoefficientOrigin::Borrowed { reference } => Self::Borrowed {
                reference: reference.clone(),
            },
            _ => return Err(BindingError::Unsupported("coefficient origin")),
        })
    }

    /// The object for the origin of a table, or `None` for a table of the
    /// caller's own numbers, which is written without an origin.
    ///
    /// # Errors
    ///
    /// As [`Self::from_core`].
    pub fn of_table(table: &CoefficientTable) -> Result<Option<Self>, BindingError> {
        Ok(match Self::from_core(table.origin())? {
            Self::Given {} => None,
            origin => Some(origin),
        })
    }

    /// The table with this origin marked on it.
    fn mark(&self, table: CoefficientTable) -> CoefficientTable {
        match self {
            Self::Given {} => table,
            Self::Estimated { method } => table.marked_estimated(match method {
                EstimationMethodValue::Spin73 => EstimationMethod::Spin73,
                EstimationMethodValue::Moore72 => EstimationMethod::Moore72,
            }),
            Self::Borrowed { reference } => table.marked_borrowed(reference),
        }
    }
}

/// An aerodynamic coefficient table of `[mach, coefficient]` points.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct CoefficientTableInput {
    /// The points.
    pub points: Vec<(f64, f64)>,
    /// The interpolation method.
    #[serde(default)]
    pub interpolation: InterpolationInput,
    /// Where the numbers come from; the caller's own when absent.
    #[serde(default)]
    pub origin: Option<OriginValue>,
    /// Whether a fit of this library to observations has corrected the
    /// table; not when absent.
    #[serde(default)]
    pub fitted: bool,
}

impl CoefficientTableInput {
    /// Builds the core table, marked with its origin and, if it is
    /// fitted, with that.
    ///
    /// # Errors
    ///
    /// Any error of the core constructor.
    pub fn build(&self) -> Result<CoefficientTable, BindingError> {
        let table = CoefficientTable::with_interpolation(&self.points, self.interpolation.build())?;
        let table = match &self.origin {
            Some(origin) => origin.mark(table),
            None => table,
        };
        Ok(if self.fitted {
            table.marked_fitted()
        } else {
            table
        })
    }
}

/// One Mach row of a yaw-dependent coefficient table.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct YawCoefficientRowInput {
    /// Mach number.
    pub mach: f64,
    /// `[total angle of attack (rad), coefficient]` points.
    pub points: Vec<(f64, f64)>,
}

/// A coefficient tabulated against Mach number and total angle of attack.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct YawCoefficientTableInput {
    /// The rows, one per Mach number.
    pub rows: Vec<YawCoefficientRowInput>,
}

impl YawCoefficientTableInput {
    /// Builds the core table.
    ///
    /// # Errors
    ///
    /// Any error of the core constructor.
    pub fn build(&self) -> Result<YawCoefficientTable, BindingError> {
        let rows: Vec<(f64, Vec<(Angle, f64)>)> = self
            .rows
            .iter()
            .map(|row| {
                (
                    row.mach,
                    row.points
                        .iter()
                        .map(|&(a, c)| (Angle::from_radians(a), c))
                        .collect(),
                )
            })
            .collect();
        Ok(YawCoefficientTable::new(&rows)?)
    }
}

/// The direction of a rifling twist.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum TwistDirection {
    /// Right hand (clockwise seen from behind).
    Right,
    /// Left hand.
    Left,
}

/// A rifling twist.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct TwistInput {
    /// Length per turn, m.
    pub length: f64,
    /// Direction.
    pub direction: TwistDirection,
}

impl TwistInput {
    /// Builds the core twist.
    ///
    /// # Errors
    ///
    /// Any error of the core constructors.
    pub fn build(&self) -> Result<Twist, BindingError> {
        let length = Length::from_meters(self.length);
        Ok(match self.direction {
            TwistDirection::Right => Twist::right_hand(length)?,
            TwistDirection::Left => Twist::left_hand(length)?,
        })
    }
}

/// The inputs of Miller's empirical stability rule (SI units).
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct MillerStabilityInput {
    /// Bullet mass, kg.
    pub mass: f64,
    /// Bullet diameter, m.
    pub diameter: f64,
    /// Total bullet length, m.
    pub length: f64,
    /// The twist.
    pub twist: TwistInput,
    /// Length of the metal part of a plastic-tipped bullet, m.
    #[serde(default)]
    pub metal_length: Option<f64>,
    /// Muzzle velocity, m/s.
    #[serde(default)]
    pub muzzle_velocity: Option<f64>,
    /// Air density, kg/m³.
    #[serde(default)]
    pub air_density: Option<f64>,
}

impl MillerStabilityInput {
    /// Builds the core rule.
    ///
    /// # Errors
    ///
    /// Any error of the core constructors.
    pub fn build(&self) -> Result<MillerStability, BindingError> {
        let mut rule = MillerStability::new(
            Mass::from_kilograms(self.mass),
            Length::from_meters(self.diameter),
            Length::from_meters(self.length),
            self.twist.build()?,
        )?;
        if let Some(metal_length) = self.metal_length {
            rule = rule.with_metal_length(Length::from_meters(metal_length))?;
        }
        if let Some(muzzle_velocity) = self.muzzle_velocity {
            rule = rule.with_muzzle_velocity(Velocity::from_meters_per_second(muzzle_velocity))?;
        }
        if let Some(air_density) = self.air_density {
            rule = rule.with_air_density(Density::from_kilograms_per_cubic_meter(air_density))?;
        }
        Ok(rule)
    }
}

/// Spin properties: mass (kg), diameter (m), moments of inertia (kg·m²),
/// twist and optional coefficient tables.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct SpinInput {
    /// Mass, kg.
    pub mass: f64,
    /// Reference diameter, m.
    pub diameter: f64,
    /// Axial moment of inertia, kg·m².
    pub axial_moment_of_inertia: f64,
    /// Transverse moment of inertia, kg·m².
    pub transverse_moment_of_inertia: f64,
    /// The twist.
    pub twist: TwistInput,
    /// Spin damping moment coefficient C_lp.
    #[serde(default)]
    pub spin_damping: Option<CoefficientTableInput>,
    /// Overturning moment coefficient C_Mα.
    #[serde(default)]
    pub overturning_moment: Option<CoefficientTableInput>,
    /// Lift force coefficient C_Lα.
    #[serde(default)]
    pub lift_force: Option<CoefficientTableInput>,
    /// Pitch damping moment coefficient sum C_Mq + C_Mα̇.
    #[serde(default)]
    pub pitch_damping: Option<CoefficientTableInput>,
    /// Magnus moment coefficient C_Mpα.
    #[serde(default)]
    pub magnus_moment: Option<CoefficientTableInput>,
    /// Magnus force coefficient C_Npα.
    #[serde(default)]
    pub magnus_force: Option<CoefficientTableInput>,
    /// Yaw drag coefficient C_Dδ².
    #[serde(default)]
    pub yaw_drag: Option<CoefficientTableInput>,
    /// Yaw term C_Mα2 of the overturning moment coefficient.
    #[serde(default)]
    pub overturning_moment_yaw_term: Option<CoefficientTableInput>,
    /// Magnus moment coefficient versus Mach number and total angle of
    /// attack.
    #[serde(default)]
    pub yaw_dependent_magnus_moment: Option<YawCoefficientTableInput>,
    /// Pitch damping force coefficient sum C_Nq + C_Nα̇.
    #[serde(default)]
    pub pitch_damping_force: Option<CoefficientTableInput>,
}

impl SpinInput {
    /// Builds the core spin properties.
    ///
    /// # Errors
    ///
    /// Any error of the core constructors.
    pub fn build(&self) -> Result<SpinProperties, BindingError> {
        let mut spin = SpinProperties::new(
            Mass::from_kilograms(self.mass),
            Length::from_meters(self.diameter),
            MomentOfInertia::from_kilogram_square_meters(self.axial_moment_of_inertia),
            MomentOfInertia::from_kilogram_square_meters(self.transverse_moment_of_inertia),
            self.twist.build()?,
        )?;
        if let Some(t) = &self.spin_damping {
            spin = spin.with_spin_damping(t.build()?);
        }
        if let Some(t) = &self.overturning_moment {
            spin = spin.with_overturning_moment(t.build()?);
        }
        if let Some(t) = &self.lift_force {
            spin = spin.with_lift_force(t.build()?);
        }
        if let Some(t) = &self.pitch_damping {
            spin = spin.with_pitch_damping(t.build()?);
        }
        if let Some(t) = &self.magnus_moment {
            spin = spin.with_magnus_moment(t.build()?);
        }
        if let Some(t) = &self.magnus_force {
            spin = spin.with_magnus_force(t.build()?);
        }
        if let Some(t) = &self.yaw_drag {
            spin = spin.with_yaw_drag(t.build()?);
        }
        if let Some(t) = &self.overturning_moment_yaw_term {
            spin = spin.with_overturning_moment_yaw_term(t.build()?);
        }
        if let Some(t) = &self.yaw_dependent_magnus_moment {
            spin = spin.with_yaw_dependent_magnus_moment(t.build()?);
        }
        if let Some(t) = &self.pitch_damping_force {
            spin = spin.with_pitch_damping_force(t.build()?);
        }
        Ok(spin)
    }
}

/// Aerodynamic coefficients at one Mach number (dimensionless).
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct CoefficientsInput {
    /// C_D.
    pub drag: f64,
    /// C_Lα.
    pub lift_force: f64,
    /// C_Mα.
    pub overturning_moment: f64,
    /// C_Mq + C_Mα̇.
    pub pitch_damping: f64,
    /// C_Mpα.
    pub magnus_moment: f64,
    /// C_Npα (absent: zero; it does not enter the linear theory).
    #[serde(default)]
    pub magnus_force: f64,
}

impl CoefficientsInput {
    /// The core coefficients.
    #[must_use]
    pub fn build(&self) -> AerodynamicCoefficients {
        AerodynamicCoefficients::default()
            .with_drag(self.drag)
            .with_lift_force(self.lift_force)
            .with_overturning_moment(self.overturning_moment)
            .with_pitch_damping(self.pitch_damping)
            .with_magnus_moment(self.magnus_moment)
            .with_magnus_force(self.magnus_force)
    }
}

/// The dimensionless inputs of the linear stability theory.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct StabilityParametersInput {
    /// ρ S d / (2m).
    pub density_factor: f64,
    /// m d²/I_x.
    pub axial_inertia_factor: f64,
    /// m d²/I_y.
    pub transverse_inertia_factor: f64,
    /// p d / V, rad per caliber.
    pub spin_ratio: f64,
    /// The coefficients.
    pub coefficients: CoefficientsInput,
}

impl StabilityParametersInput {
    /// The core parameters.
    #[must_use]
    pub fn build(&self) -> StabilityParameters {
        StabilityParameters::default()
            .with_density_factor(self.density_factor)
            .with_axial_inertia_factor(self.axial_inertia_factor)
            .with_transverse_inertia_factor(self.transverse_inertia_factor)
            .with_spin_ratio(self.spin_ratio)
            .with_coefficients(self.coefficients.build())
    }
}

/// The conditions at the muzzle for the aerodynamic jump (SI units).
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct MuzzleConditionsInput {
    /// Muzzle velocity, m/s.
    pub muzzle_velocity: f64,
    /// Mach number at the muzzle.
    pub mach: f64,
    /// Air density, kg/m³.
    pub density: f64,
    /// Wind across the bore toward the rifle's right, m/s.
    #[serde(default)]
    pub crosswind: f64,
    /// Wind across the bore toward the rifle's top, m/s.
    #[serde(default)]
    pub vertical_wind: f64,
}

impl MuzzleConditionsInput {
    /// The core conditions.
    #[must_use]
    pub fn build(&self) -> MuzzleConditions {
        MuzzleConditions::new(
            Velocity::from_meters_per_second(self.muzzle_velocity),
            self.mach,
            Density::from_kilograms_per_cubic_meter(self.density),
        )
        .with_crosswind(Velocity::from_meters_per_second(self.crosswind))
        .with_vertical_wind(Velocity::from_meters_per_second(self.vertical_wind))
    }
}

/// The rotation of the earth: latitude and azimuth of the line of sight, rad.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct EarthRotationInput {
    /// Latitude, rad (positive north).
    pub latitude: f64,
    /// Azimuth of the line of sight (horizontal projection), rad clockwise
    /// from true north.
    pub azimuth: f64,
}

impl EarthRotationInput {
    /// Builds the core value.
    ///
    /// # Errors
    ///
    /// Any error of the core constructor.
    pub fn build(&self) -> Result<EarthRotation, BindingError> {
        Ok(EarthRotation::new(
            Angle::from_radians(self.latitude),
            Angle::from_radians(self.azimuth),
        )?)
    }
}

/// WGS 84 normal gravity along the trajectory: geodetic latitude (rad),
/// ellipsoidal height of the muzzle (m) and azimuth of fire (rad).
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct NormalGravityInput {
    /// Geodetic latitude of the muzzle, rad (positive north).
    pub latitude: f64,
    /// Height of the muzzle above the WGS 84 ellipsoid, m.
    pub ellipsoidal_height: f64,
    /// Azimuth of fire (the line of sight's horizontal projection), rad
    /// clockwise from true north.
    pub azimuth: f64,
}

impl NormalGravityInput {
    /// Builds the core value.
    ///
    /// # Errors
    ///
    /// Any error of the core constructor.
    pub fn build(&self) -> Result<NormalGravity, BindingError> {
        Ok(NormalGravity::new(
            Angle::from_radians(self.latitude),
            Length::from_meters(self.ellipsoidal_height),
            Angle::from_radians(self.azimuth),
        )?)
    }
}

/// A projectile: a drag model and either a ballistic coefficient (with an
/// optional mass) or a mass, diameter and form factor.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ProjectileInput {
    /// The drag model.
    pub drag: DragInput,
    /// The ballistic coefficient referenced to the drag model.
    #[serde(default)]
    pub ballistic_coefficient: Option<BallisticCoefficientInput>,
    /// Mass, kg.
    #[serde(default)]
    pub mass: Option<f64>,
    /// Reference diameter, m.
    #[serde(default)]
    pub diameter: Option<f64>,
    /// Form factor relative to the drag model.
    #[serde(default)]
    pub form_factor: Option<f64>,
    /// Spin properties.
    #[serde(default)]
    pub spin: Option<SpinInput>,
}

impl ProjectileInput {
    /// Builds the core projectile.
    ///
    /// # Errors
    ///
    /// [`BindingError::InvalidInput`] if the fields do not describe the
    /// projectile in one of the two ways, and any error of the core
    /// constructors.
    pub fn build(&self) -> Result<Projectile<AnyDrag>, BindingError> {
        let projectile = self.build_point_mass()?;
        Ok(match &self.spin {
            Some(spin) => projectile.with_spin(spin.build()?),
            None => projectile,
        })
    }

    fn build_point_mass(&self) -> Result<Projectile<AnyDrag>, BindingError> {
        let drag = self.drag.build()?;
        match (&self.ballistic_coefficient, self.diameter, self.form_factor) {
            (Some(bc), None, None) => {
                let projectile = Projectile::new(drag, bc.build()?);
                Ok(match self.mass {
                    Some(m) => projectile.with_mass(Mass::from_kilograms(m))?,
                    None => projectile,
                })
            }
            (None, Some(d), Some(i)) => {
                let Some(m) = self.mass else {
                    return Err(invalid(
                        "projectile: `mass` is required with `diameter` and `formFactor`",
                    ));
                };
                Ok(Projectile::from_mass_and_diameter(
                    drag,
                    Mass::from_kilograms(m),
                    Length::from_meters(d),
                    i,
                )?)
            }
            _ => Err(invalid(
                "projectile needs either `ballisticCoefficient` (and optionally `mass`), \
                 or `mass`, `diameter` and `formFactor`",
            )),
        }
    }
}

/// An atmosphere model.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum AtmosphereInput {
    /// U.S. Standard Atmosphere, 1976. (A struct variant, so that unknown
    /// fields are rejected.)
    Standard {},
    /// Measured site conditions.
    Site {
        /// Site altitude above mean sea level, m.
        altitude: f64,
        /// Station pressure, Pa.
        pressure: f64,
        /// Air temperature, K.
        temperature: f64,
        /// Relative humidity, fraction 0 to 1.
        #[serde(default)]
        relative_humidity: Option<f64>,
        /// Dew point, K.
        #[serde(default)]
        dew_point: Option<f64>,
        /// CO₂ mole fraction.
        #[serde(default)]
        carbon_dioxide_fraction: Option<f64>,
    },
    /// Site atmosphere from a density altitude.
    SiteFromDensityAltitude {
        /// Site altitude, m.
        altitude: f64,
        /// Density altitude, m.
        density_altitude: f64,
        /// Air temperature, K.
        temperature: f64,
    },
    /// Army Standard Metro, standard or anchored at a site.
    ArmyStandardMetro {
        /// Site altitude, m (default zero when a site is given).
        #[serde(default)]
        altitude: Option<f64>,
        /// Site temperature, K.
        #[serde(default)]
        temperature: Option<f64>,
        /// Site station pressure, Pa.
        #[serde(default)]
        pressure: Option<f64>,
    },
    /// Uniform air.
    Uniform {
        /// Density, kg/m³.
        density: f64,
        /// Speed of sound, m/s.
        speed_of_sound: f64,
        /// Temperature, K.
        temperature: f64,
    },
}

impl AtmosphereInput {
    /// Builds the core atmosphere.
    ///
    /// # Errors
    ///
    /// [`BindingError::InvalidInput`] for an inconsistent combination of
    /// fields, and any error of the core constructors.
    pub fn build(&self) -> Result<AnyAtmosphere, BindingError> {
        Ok(match *self {
            Self::Standard {} => AnyAtmosphere::Standard(StandardAtmosphere::new()),
            Self::Site {
                altitude,
                pressure,
                temperature,
                relative_humidity,
                dew_point,
                carbon_dioxide_fraction,
            } => {
                let humidity = match (relative_humidity, dew_point) {
                    (Some(h), None) => Humidity::Relative(h),
                    (None, Some(t)) => Humidity::DewPoint(Temperature::from_kelvin(t)),
                    _ => {
                        return Err(invalid(
                            "site atmosphere needs exactly one of `relativeHumidity` or `dewPoint`",
                        ));
                    }
                };
                let mut conditions = SiteConditions::new(
                    Length::from_meters(altitude),
                    Pressure::from_pascals(pressure),
                    Temperature::from_kelvin(temperature),
                    humidity,
                );
                if let Some(x) = carbon_dioxide_fraction {
                    conditions = conditions.with_carbon_dioxide_fraction(x);
                }
                AnyAtmosphere::Site(SiteAtmosphere::new(conditions)?)
            }
            Self::SiteFromDensityAltitude {
                altitude,
                density_altitude,
                temperature,
            } => AnyAtmosphere::Site(SiteAtmosphere::from_density_altitude(
                Length::from_meters(altitude),
                Length::from_meters(density_altitude),
                Temperature::from_kelvin(temperature),
            )?),
            Self::ArmyStandardMetro {
                altitude,
                temperature,
                pressure,
            } => match (altitude, temperature, pressure) {
                (None, None, None) => {
                    AnyAtmosphere::ArmyStandardMetro(ArmyStandardMetro::standard())
                }
                (altitude, Some(t), Some(p)) => {
                    AnyAtmosphere::ArmyStandardMetro(ArmyStandardMetro::at_site(
                        Length::from_meters(altitude.unwrap_or(0.0)),
                        Temperature::from_kelvin(t),
                        Pressure::from_pascals(p),
                    )?)
                }
                _ => {
                    return Err(invalid(
                        "armyStandardMetro needs no site fields (the standard atmosphere), \
                         or `temperature` and `pressure` (and optionally `altitude`)",
                    ));
                }
            },
            Self::Uniform {
                density,
                speed_of_sound,
                temperature,
            } => AnyAtmosphere::Uniform(UniformAtmosphere::new(
                Density::from_kilograms_per_cubic_meter(density),
                Velocity::from_meters_per_second(speed_of_sound),
                Temperature::from_kelvin(temperature),
            )?),
        })
    }
}

/// A wind that does not vary along the path.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum UniformWindInput {
    /// Components, m/s (absent components are zero).
    Constant {
        /// Downrange component (positive: tailwind).
        #[serde(default)]
        downrange: f64,
        /// Vertical component (positive: up).
        #[serde(default)]
        vertical: f64,
        /// Crossrange component (positive: to the right).
        #[serde(default)]
        crossrange: f64,
    },
    /// Horizontal wind from a compass direction.
    Compass {
        /// Speed, m/s.
        speed: f64,
        /// Direction the wind blows from, radians clockwise from north.
        from_direction: f64,
        /// Azimuth of the shot, radians clockwise from north.
        shot_azimuth: f64,
    },
    /// Horizontal wind from a clock position.
    Clock {
        /// Speed, m/s.
        speed: f64,
        /// Clock position the wind blows from (12 is from the target).
        hours: f64,
    },
}

impl UniformWindInput {
    /// Builds the core wind.
    #[must_use]
    pub fn build(&self) -> Wind {
        match *self {
            Self::Constant {
                downrange,
                vertical,
                crossrange,
            } => Wind::new(
                Velocity::from_meters_per_second(downrange),
                Velocity::from_meters_per_second(vertical),
                Velocity::from_meters_per_second(crossrange),
            ),
            Self::Compass {
                speed,
                from_direction,
                shot_azimuth,
            } => Wind::from_compass(
                Velocity::from_meters_per_second(speed),
                Angle::from_radians(from_direction),
                Angle::from_radians(shot_azimuth),
            ),
            Self::Clock { speed, hours } => {
                Wind::from_clock(Velocity::from_meters_per_second(speed), hours)
            }
        }
    }
}

/// A wind model.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum WindInput {
    /// Components, m/s (absent components are zero).
    Constant {
        /// Downrange component (positive: tailwind).
        #[serde(default)]
        downrange: f64,
        /// Vertical component (positive: up).
        #[serde(default)]
        vertical: f64,
        /// Crossrange component (positive: to the right).
        #[serde(default)]
        crossrange: f64,
    },
    /// Horizontal wind from a compass direction.
    Compass {
        /// Speed, m/s.
        speed: f64,
        /// Direction the wind blows from, radians clockwise from north.
        from_direction: f64,
        /// Azimuth of the shot, radians clockwise from north.
        shot_azimuth: f64,
    },
    /// Horizontal wind from a clock position.
    Clock {
        /// Speed, m/s.
        speed: f64,
        /// Clock position the wind blows from.
        hours: f64,
    },
    /// Piecewise constant in horizontal range: `[start (m), wind]` pairs.
    RangeSegmented {
        /// The segments.
        segments: Vec<(f64, UniformWindInput)>,
    },
    /// Linear in height above the muzzle: `[height (m), wind]` pairs.
    HeightProfile {
        /// The points.
        points: Vec<(f64, UniformWindInput)>,
    },
}

fn wind_points(points: &[(f64, UniformWindInput)]) -> Vec<(Length, Wind)> {
    points
        .iter()
        .map(|(x, w)| (Length::from_meters(*x), w.build()))
        .collect()
}

impl WindInput {
    /// Builds the core wind model.
    ///
    /// # Errors
    ///
    /// Any error of the core constructors.
    pub fn build(&self) -> Result<AnyWind, BindingError> {
        Ok(match self {
            Self::Constant {
                downrange,
                vertical,
                crossrange,
            } => AnyWind::Constant(
                UniformWindInput::Constant {
                    downrange: *downrange,
                    vertical: *vertical,
                    crossrange: *crossrange,
                }
                .build(),
            ),
            Self::Compass {
                speed,
                from_direction,
                shot_azimuth,
            } => AnyWind::Constant(
                UniformWindInput::Compass {
                    speed: *speed,
                    from_direction: *from_direction,
                    shot_azimuth: *shot_azimuth,
                }
                .build(),
            ),
            Self::Clock { speed, hours } => AnyWind::Constant(
                UniformWindInput::Clock {
                    speed: *speed,
                    hours: *hours,
                }
                .build(),
            ),
            Self::RangeSegmented { segments } => {
                AnyWind::RangeSegmented(RangeSegmentedWind::new(&wind_points(segments))?)
            }
            Self::HeightProfile { points } => {
                AnyWind::HeightProfile(HeightProfileWind::new(&wind_points(points))?)
            }
        })
    }
}

/// The integration method.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum IntegratorInput {
    /// Adaptive RK4; absent tolerances keep the core defaults.
    Adaptive {
        /// Relative tolerance.
        #[serde(default)]
        relative_tolerance: Option<f64>,
        /// Position tolerance, m.
        #[serde(default)]
        position_tolerance: Option<f64>,
        /// Velocity tolerance, m/s.
        #[serde(default)]
        velocity_tolerance: Option<f64>,
        /// Spin rate tolerance, rad/s.
        #[serde(default)]
        spin_tolerance: Option<f64>,
        /// Axis tolerance (six-degree-of-freedom model), dimensionless.
        #[serde(default)]
        axis_tolerance: Option<f64>,
        /// Angular momentum tolerance (six-degree-of-freedom model), rad/s.
        #[serde(default)]
        angular_momentum_tolerance: Option<f64>,
    },
    /// Fixed-step RK4.
    Fixed {
        /// Time step, s.
        step: f64,
    },
}

impl IntegratorInput {
    /// Builds the core integrator. Absent adaptive tolerances keep the
    /// defaults of `AdaptiveTolerances`.
    ///
    /// # Errors
    ///
    /// None at present; the tolerances are validated when a trajectory is
    /// computed.
    pub fn build(&self) -> Result<Integrator, BindingError> {
        match *self {
            Self::Adaptive {
                relative_tolerance,
                position_tolerance,
                velocity_tolerance,
                spin_tolerance,
                axis_tolerance,
                angular_momentum_tolerance,
            } => {
                let mut tolerances = AdaptiveTolerances::default();
                if let Some(x) = relative_tolerance {
                    tolerances = tolerances.with_relative(x);
                }
                if let Some(x) = position_tolerance {
                    tolerances = tolerances.with_position(Length::from_meters(x));
                }
                if let Some(x) = velocity_tolerance {
                    tolerances = tolerances.with_velocity(Velocity::from_meters_per_second(x));
                }
                if let Some(x) = spin_tolerance {
                    tolerances = tolerances.with_spin(AngularVelocity::from_radians_per_second(x));
                }
                if let Some(x) = axis_tolerance {
                    tolerances = tolerances.with_axis(x);
                }
                if let Some(x) = angular_momentum_tolerance {
                    tolerances = tolerances
                        .with_angular_momentum(AngularVelocity::from_radians_per_second(x));
                }
                Ok(Integrator::AdaptiveRungeKutta4(tolerances))
            }
            Self::Fixed { step } => Ok(Integrator::FixedRungeKutta4 {
                step: Time::from_seconds(step),
            }),
        }
    }
}

/// The formula for the yaw of repose.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum YawOfReposeInput {
    /// McCoy (9.56).
    #[default]
    LieskeReiter,
    /// McCoy (9.57).
    Classical,
    /// McCoy (9.61).
    Bradley,
}

/// The trajectory model.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum ModelInput {
    /// The point-mass model.
    PointMass,
    /// The modified point-mass model; an absent formula keeps the core
    /// default.
    ModifiedPointMass {
        /// The yaw-of-repose formula.
        #[serde(default)]
        yaw_of_repose: Option<YawOfReposeInput>,
    },
    /// The six-degree-of-freedom model; absent launch values are zero.
    SixDegreesOfFreedom {
        /// Initial pitch of the axis above the bore, rad.
        #[serde(default)]
        pitch: Option<f64>,
        /// Initial yaw of the axis to the right of the bore, rad.
        #[serde(default)]
        yaw: Option<f64>,
        /// Initial angular velocity about the upward axis, rad/s (positive
        /// nose left).
        #[serde(default)]
        angular_velocity_about_y: Option<f64>,
        /// Initial angular velocity about the rightward axis, rad/s
        /// (positive nose up).
        #[serde(default)]
        angular_velocity_about_z: Option<f64>,
    },
}

impl ModelInput {
    /// The core model.
    #[must_use]
    pub fn build(&self) -> Model {
        match *self {
            Self::PointMass => Model::PointMass,
            Self::ModifiedPointMass { yaw_of_repose } => Model::ModifiedPointMass {
                yaw_of_repose: match yaw_of_repose {
                    None => YawOfRepose::default(),
                    Some(YawOfReposeInput::LieskeReiter) => YawOfRepose::LieskeReiter,
                    Some(YawOfReposeInput::Classical) => YawOfRepose::Classical,
                    Some(YawOfReposeInput::Bradley) => YawOfRepose::Bradley,
                },
            },
            Self::SixDegreesOfFreedom {
                pitch,
                yaw,
                angular_velocity_about_y,
                angular_velocity_about_z,
            } => {
                let mut launch = SixDofLaunch::default();
                if let Some(a) = pitch {
                    launch = launch.with_pitch(Angle::from_radians(a));
                }
                if let Some(a) = yaw {
                    launch = launch.with_yaw(Angle::from_radians(a));
                }
                if let Some(w) = angular_velocity_about_y {
                    launch = launch
                        .with_angular_velocity_about_y(AngularVelocity::from_radians_per_second(w));
                }
                if let Some(w) = angular_velocity_about_z {
                    launch = launch
                        .with_angular_velocity_about_z(AngularVelocity::from_radians_per_second(w));
                }
                Model::SixDegreesOfFreedom(launch)
            }
        }
    }
}

/// A shot. Angles in radians, lengths in metres, speeds in m/s, gravity in
/// m/s². Absent optional fields keep the core defaults of `Shot::new`.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ShotInput {
    /// The projectile.
    pub projectile: ProjectileInput,
    /// The atmosphere.
    pub atmosphere: AtmosphereInput,
    /// Muzzle velocity, m/s.
    pub muzzle_velocity: f64,
    /// Bore elevation relative to the line of sight, rad.
    #[serde(default)]
    pub elevation: Option<f64>,
    /// Bore windage angle relative to the line of sight, rad.
    #[serde(default)]
    pub windage: Option<f64>,
    /// Sight height above the bore, m.
    #[serde(default)]
    pub sight_height: Option<f64>,
    /// Lateral sight offset, m (positive: sight to the right).
    #[serde(default)]
    pub lateral_sight_offset: Option<f64>,
    /// Line-of-sight angle above the horizontal, rad.
    #[serde(default)]
    pub line_of_sight_angle: Option<f64>,
    /// Cant, rad (positive: top of the rifle to the right).
    #[serde(default)]
    pub cant: Option<f64>,
    /// Muzzle altitude above mean sea level, m.
    #[serde(default)]
    pub muzzle_altitude: Option<f64>,
    /// Magnitude of gravity, m/s² (constant along the path).
    #[serde(default)]
    pub gravity: Option<f64>,
    /// WGS 84 normal gravity at the projectile's position, instead of a
    /// constant magnitude. Not together with `gravity`.
    #[serde(default)]
    pub normal_gravity: Option<NormalGravityInput>,
    /// The wind.
    #[serde(default)]
    pub wind: Option<WindInput>,
    /// The integration method.
    #[serde(default)]
    pub integrator: Option<IntegratorInput>,
    /// Maximum number of integration steps.
    #[serde(default)]
    pub max_steps: Option<u64>,
    /// The rotation of the earth (Coriolis acceleration).
    #[serde(default)]
    pub earth_rotation: Option<EarthRotationInput>,
    /// Whether to apply the aerodynamic jump due to the wind at the muzzle.
    #[serde(default)]
    pub aerodynamic_jump: Option<bool>,
    /// The trajectory model.
    #[serde(default)]
    pub model: Option<ModelInput>,
    /// The largest yaw of repose accepted, rad.
    #[serde(default)]
    pub yaw_of_repose_limit: Option<f64>,
}

impl ShotInput {
    /// Builds the core shot.
    ///
    /// # Errors
    ///
    /// Any error building its parts.
    pub fn build(&self) -> Result<AnyShot, BindingError> {
        let wind = match &self.wind {
            Some(w) => w.build()?,
            None => AnyWind::Constant(Wind::default()),
        };
        let mut shot = Shot::new(
            self.projectile.build()?,
            self.atmosphere.build()?,
            Velocity::from_meters_per_second(self.muzzle_velocity),
        )
        .with_wind(wind);
        if let Some(a) = self.elevation {
            shot = shot.with_elevation(Angle::from_radians(a));
        }
        if let Some(a) = self.windage {
            shot = shot.with_windage(Angle::from_radians(a));
        }
        if let Some(h) = self.sight_height {
            shot = shot.with_sight_height(Length::from_meters(h));
        }
        if let Some(l) = self.lateral_sight_offset {
            shot = shot.with_lateral_sight_offset(Length::from_meters(l));
        }
        if let Some(a) = self.line_of_sight_angle {
            shot = shot.with_line_of_sight_angle(Angle::from_radians(a));
        }
        if let Some(a) = self.cant {
            shot = shot.with_cant(Angle::from_radians(a));
        }
        if let Some(z) = self.muzzle_altitude {
            shot = shot.with_muzzle_altitude(Length::from_meters(z));
        }
        if self.gravity.is_some() && self.normal_gravity.is_some() {
            return Err(invalid(
                "shot: give either `gravity` (constant) or `normalGravity`, not both",
            ));
        }
        if let Some(g) = self.gravity {
            shot = shot.with_gravity(Acceleration::from_meters_per_second_squared(g));
        }
        if let Some(g) = &self.normal_gravity {
            shot = shot.with_normal_gravity(g.build()?);
        }
        if let Some(i) = &self.integrator {
            shot = shot.with_integrator(i.build()?);
        }
        if let Some(n) = self.max_steps {
            shot = shot.with_max_steps(n);
        }
        if let Some(r) = &self.earth_rotation {
            shot = shot.with_earth_rotation(r.build()?);
        }
        if let Some(jump) = self.aerodynamic_jump {
            shot = shot.with_aerodynamic_jump(jump);
        }
        if let Some(model) = &self.model {
            shot = shot.with_model(model.build());
        }
        if let Some(limit) = self.yaw_of_repose_limit {
            shot = shot.with_yaw_of_repose_limit(Angle::from_radians(limit));
        }
        Ok(shot)
    }
}

/// The desired point of impact relative to the line of sight, m (absent
/// components are zero).
#[derive(Debug, Clone, Copy, PartialEq, Default, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ZeroOffsetInput {
    /// Height above the line of sight, m.
    #[serde(default)]
    pub height: f64,
    /// Horizontal offset to the right, m.
    #[serde(default)]
    pub windage: f64,
}

impl ZeroOffsetInput {
    /// Builds the core zero offset.
    #[must_use]
    pub fn build(&self) -> ZeroOffset {
        ZeroOffset::new(
            Length::from_meters(self.height),
            Length::from_meters(self.windage),
        )
    }
}

/// A muzzle velocity relation to propellant temperature.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum MuzzleVelocityInput {
    /// Linear sensitivity about a reference point.
    Linear {
        /// Reference muzzle velocity, m/s.
        reference_velocity: f64,
        /// Reference temperature, K.
        reference_temperature: f64,
        /// Sensitivity, (m/s)/K.
        sensitivity: f64,
    },
    /// `[temperature (K), velocity (m/s)]` points.
    Table {
        /// The points.
        points: Vec<(f64, f64)>,
    },
}

impl MuzzleVelocityInput {
    /// Builds the core relation.
    ///
    /// # Errors
    ///
    /// Any error of the core constructors.
    pub fn build(&self) -> Result<MuzzleVelocity, BindingError> {
        Ok(match self {
            Self::Linear {
                reference_velocity,
                reference_temperature,
                sensitivity,
            } => MuzzleVelocity::linear(
                Velocity::from_meters_per_second(*reference_velocity),
                Temperature::from_kelvin(*reference_temperature),
                TemperatureSensitivity::from_meters_per_second_per_kelvin(*sensitivity),
            )?,
            Self::Table { points } => {
                let points: Vec<(Temperature, Velocity)> = points
                    .iter()
                    .map(|&(t, v)| {
                        (
                            Temperature::from_kelvin(t),
                            Velocity::from_meters_per_second(v),
                        )
                    })
                    .collect();
                MuzzleVelocity::table(&points)?
            }
        })
    }
}

/// Formats a deserialization error for [`BindingError::InvalidInput`].
pub fn describe(what: &str, error: &impl core::fmt::Display) -> BindingError {
    invalid(format!("{what}: {error}"))
}

/// The boundary-layer assumption of the drag estimator.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum BoundaryLayerInput {
    /// Laminar on the nose, turbulent on the afterbody.
    LaminarTurbulent,
    /// Turbulent over the whole body.
    TurbulentTurbulent,
}

/// Projectile geometry for the drag estimator. The reference diameter is in
/// metres; every other length is in calibres.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ProjectileGeometryInput {
    /// Reference diameter, m.
    pub reference_diameter: f64,
    /// Total length, calibres.
    pub total_length: f64,
    /// Nose length, calibres.
    pub nose_length: f64,
    /// Headshape parameter R_T/R.
    pub headshape: f64,
    /// Boundary-layer assumption.
    pub boundary_layer: BoundaryLayerInput,
    /// Boattail length, calibres (with `baseDiameter`). A length of 0 with
    /// a base diameter of 1 means no boattail, as in the core.
    #[serde(default)]
    pub boattail_length: Option<f64>,
    /// Base diameter, calibres (with `boattailLength`).
    #[serde(default)]
    pub base_diameter: Option<f64>,
    /// Meplat diameter, calibres.
    #[serde(default)]
    pub meplat_diameter: Option<f64>,
    /// Rotating-band diameter, calibres.
    #[serde(default)]
    pub band_diameter: Option<f64>,
}

impl ProjectileGeometryInput {
    /// Builds the core value.
    ///
    /// # Errors
    ///
    /// [`BindingError::InvalidInput`] if only one of `boattailLength` and
    /// `baseDiameter` is given; any error of the core constructors.
    pub fn build(&self) -> Result<ProjectileGeometry, BindingError> {
        let boundary_layer = match self.boundary_layer {
            BoundaryLayerInput::LaminarTurbulent => BoundaryLayer::LaminarTurbulent,
            BoundaryLayerInput::TurbulentTurbulent => BoundaryLayer::TurbulentTurbulent,
        };
        let mut geometry = ProjectileGeometry::new(
            Length::from_meters(self.reference_diameter),
            self.total_length,
            self.nose_length,
            self.headshape,
            boundary_layer,
        )?;
        match (self.boattail_length, self.base_diameter) {
            (Some(length), Some(diameter)) => {
                geometry = geometry.with_boattail(length, diameter)?;
            }
            (None, None) => {}
            _ => {
                return Err(invalid(
                    "geometry: give both `boattailLength` and `baseDiameter`, or neither",
                ));
            }
        }
        if let Some(d) = self.meplat_diameter {
            geometry = geometry.with_meplat_diameter(d)?;
        }
        if let Some(d) = self.band_diameter {
            geometry = geometry.with_band_diameter(d)?;
        }
        Ok(geometry)
    }
}

/// Options for building a drag table from a drag estimate.
#[derive(Debug, Clone, Copy, PartialEq, Default, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct EstimatedDragTableOptions {
    /// The interpolation method.
    #[serde(default)]
    pub interpolation: InterpolationInput,
    /// Interpolate across the unverified Mach band instead of refusing a
    /// table with points on both sides of it.
    #[serde(default)]
    pub interpolate_unverified_band: bool,
}

/// A point of a profile: axial coordinate and radius, m.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ProfilePointInput {
    /// Axial coordinate, m.
    pub x: f64,
    /// Radius, m.
    pub radius: f64,
}

/// The side to which an arc of a profile bulges.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum CurvatureInput {
    /// Away from the axis (an ogive).
    Convex,
    /// Toward the axis (a flare or fillet).
    Concave,
}

/// A segment of a profile, ending at the point (`x`, `radius`), m.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum ProfileSegmentInput {
    /// A straight line (or, with `x` unchanged, a step).
    Line {
        /// Axial coordinate of the end point, m.
        x: f64,
        /// Radius at the end point, m.
        radius: f64,
    },
    /// A circular arc.
    Arc {
        /// Axial coordinate of the end point, m.
        x: f64,
        /// Radius at the end point, m.
        radius: f64,
        /// Radius of the arc, m.
        arc_radius: f64,
        /// The side to which the arc bulges.
        curvature: CurvatureInput,
    },
    /// The convex arc tangent to the axis direction at its end point.
    TangentOgive {
        /// Axial coordinate of the end point, m.
        x: f64,
        /// Radius at the end point, m.
        radius: f64,
    },
}

/// The meridian profile of a solid of revolution.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct ProfileInput {
    /// The start point (the nose end).
    pub start: ProfilePointInput,
    /// The segments, in order from the start point.
    pub segments: Vec<ProfileSegmentInput>,
}

impl ProfileInput {
    /// Builds the core value.
    ///
    /// # Errors
    ///
    /// Any error of the core builder.
    pub fn build(&self) -> Result<Profile, BindingError> {
        let length = Length::from_meters;
        let mut builder = Profile::builder(length(self.start.x), length(self.start.radius));
        for segment in &self.segments {
            builder = match *segment {
                ProfileSegmentInput::Line { x, radius } => {
                    builder.line_to(length(x), length(radius))
                }
                ProfileSegmentInput::Arc {
                    x,
                    radius,
                    arc_radius,
                    curvature,
                } => builder.arc_to(
                    length(x),
                    length(radius),
                    length(arc_radius),
                    match curvature {
                        CurvatureInput::Convex => Curvature::Convex,
                        CurvatureInput::Concave => Curvature::Concave,
                    },
                ),
                ProfileSegmentInput::TangentOgive { x, radius } => {
                    builder.tangent_ogive_to(length(x), length(radius))
                }
            };
        }
        Ok(builder.build()?)
    }
}

/// A region inside a body: an insert of another material, or a cavity.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct RegionInput {
    /// The region's profile.
    pub profile: ProfileInput,
    /// Its density, kg/m³; absent (or null) for a cavity.
    #[serde(default)]
    pub density: Option<f64>,
}

/// A body of revolution made of uniform-density regions.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct BodyInput {
    /// The outer profile.
    pub profile: ProfileInput,
    /// Density of the outer body, kg/m³.
    pub density: f64,
    /// Inserts and cavities, added in order.
    #[serde(default)]
    pub regions: Vec<RegionInput>,
}

impl BodyInput {
    /// Builds the core value: the outer body, then the regions in order.
    ///
    /// # Errors
    ///
    /// Any error of the core constructors.
    pub fn build(&self) -> Result<Body, BindingError> {
        let density = Density::from_kilograms_per_cubic_meter;
        let mut body = Body::new(self.profile.build()?, density(self.density))?;
        for region in &self.regions {
            let profile = region.profile.build()?;
            body = match region.density {
                Some(value) => body.with_insert(profile, density(value))?,
                None => body.with_cavity(profile)?,
            };
        }
        Ok(body)
    }
}

/// Projectile geometry for the SPIN-73 coefficient estimator. The
/// reference diameter is in metres; every other length is in calibres.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct Spin73GeometryInput {
    /// Reference diameter, m.
    pub reference_diameter: f64,
    /// Total length, calibres.
    pub total_length: f64,
    /// Nose length, calibres.
    pub nose_length: f64,
    /// Boattail length, calibres; absent for a square base.
    #[serde(default)]
    pub boattail_length: Option<f64>,
    /// Centre of gravity, calibres aft of the nose tip.
    pub center_of_gravity: f64,
    /// Meplat diameter, calibres; absent if not stated.
    #[serde(default)]
    pub meplat_diameter: Option<f64>,
    /// Rotating band diameter, calibres; absent if not stated.
    #[serde(default)]
    pub band_diameter: Option<f64>,
}

impl Spin73GeometryInput {
    /// Builds the core value.
    ///
    /// # Errors
    ///
    /// Any error of the core constructors.
    pub fn build(&self) -> Result<Spin73Geometry, BindingError> {
        let geometry = Spin73Geometry::new(
            Length::from_meters(self.reference_diameter),
            self.total_length,
            self.nose_length,
            self.center_of_gravity,
        )?;
        let mut geometry = match self.boattail_length {
            Some(length) => geometry.with_boattail(length)?,
            None => geometry,
        };
        if let Some(diameter) = self.meplat_diameter {
            geometry = geometry.with_meplat_diameter(diameter)?;
        }
        if let Some(diameter) = self.band_diameter {
            geometry = geometry.with_band_diameter(diameter)?;
        }
        Ok(geometry)
    }
}

/// A coefficient of the SPIN-73 estimator.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum Spin73CoefficientInput {
    /// Spin damping moment coefficient.
    SpinDamping,
    /// Magnus force coefficient.
    MagnusForce,
    /// Magnus moment coefficient at small yaw.
    MagnusMoment,
    /// Pitch damping moment coefficient sum.
    PitchDamping,
}

impl Spin73CoefficientInput {
    /// The core value.
    #[must_use]
    pub fn build(self) -> Spin73Coefficient {
        match self {
            Self::SpinDamping => Spin73Coefficient::SpinDamping,
            Self::MagnusForce => Spin73Coefficient::MagnusForce,
            Self::MagnusMoment => Spin73Coefficient::MagnusMoment,
            Self::PitchDamping => Spin73Coefficient::PitchDamping,
        }
    }
}

/// Options for building a coefficient table from a SPIN-73 estimate.
#[derive(Debug, Clone, Copy, PartialEq, Default, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct Spin73TableOptions {
    /// The interpolation method.
    #[serde(default)]
    pub interpolation: InterpolationInput,
    /// The closed Mach interval `[min, max]` to restrict the table to;
    /// absent for all 17 Mach numbers.
    #[serde(default)]
    pub mach_range: Option<(f64, f64)>,
}

/// Projectile geometry for the Moore 1972 normal-force estimator, in one
/// of four forms.
#[derive(Debug, Clone, PartialEq, Deserialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase",
    deny_unknown_fields
)]
pub enum Moore72GeometryInput {
    /// The exact profile of the body.
    Profile {
        /// The profile, m.
        profile: ProfileInput,
        /// Axial coordinate of the centre of gravity in the coordinate of
        /// the profile, m.
        center_of_gravity: f64,
    },
    /// The drag estimator's description of the body.
    Geometry {
        /// The geometry.
        geometry: ProjectileGeometryInput,
        /// Centre of gravity, calibres aft of the meplat face.
        center_of_gravity_calibers: f64,
    },
    /// A table of profile points.
    Points {
        /// Reference diameter, m.
        reference_diameter: f64,
        /// The `[x, radius]` points, calibres.
        points: Vec<(f64, f64)>,
        /// The number of points along the nose: a whole number. (Read as
        /// a number because a field of a tagged object arrives as one.)
        nose_point_count: f64,
        /// Centre of gravity, calibres aft of the first point.
        center_of_gravity_calibers: f64,
    },
    /// The numbers the routine reads, stated directly.
    Dimensions {
        /// Reference diameter, m.
        reference_diameter: f64,
        /// Nose length, calibres.
        nose_length: f64,
        /// Slope of the profile at the aft end of the nose.
        nose_end_slope: f64,
        /// Nose volume, cubic calibres.
        nose_volume: f64,
        /// Afterbody length, calibres.
        afterbody_length: f64,
        /// Boattail length, calibres.
        boattail_length: f64,
        /// Base diameter, calibres.
        base_diameter: f64,
        /// Centre of gravity, calibres aft of the meplat face.
        center_of_gravity_calibers: f64,
        /// Meplat diameter, calibres; absent if not stated.
        #[serde(default)]
        meplat_diameter: Option<f64>,
    },
}

impl Moore72GeometryInput {
    /// Builds the core value.
    ///
    /// # Errors
    ///
    /// Any error of the core constructors.
    pub fn build(&self) -> Result<Moore72Geometry, BindingError> {
        Ok(match self {
            Self::Profile {
                profile,
                center_of_gravity,
            } => Moore72Geometry::from_profile(
                &profile.build()?,
                Length::from_meters(*center_of_gravity),
            )?,
            Self::Geometry {
                geometry,
                center_of_gravity_calibers,
            } => Moore72Geometry::from_geometry(&geometry.build()?, *center_of_gravity_calibers)?,
            Self::Points {
                reference_diameter,
                points,
                nose_point_count,
                center_of_gravity_calibers,
            } => {
                let count = *nose_point_count;
                let whole = (0.0..=9_007_199_254_740_992.0).contains(&count) && count % 1.0 == 0.0;
                if !whole {
                    return Err(BindingError::InvalidInput(format!(
                        "geometry.nosePointCount: expected a whole number of points, got {count}"
                    )));
                }
                // Exact: a whole number of at most 2^53.
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let count = count as usize;
                Moore72Geometry::from_points(
                    Length::from_meters(*reference_diameter),
                    points,
                    count,
                    *center_of_gravity_calibers,
                )?
            }
            Self::Dimensions {
                reference_diameter,
                nose_length,
                nose_end_slope,
                nose_volume,
                afterbody_length,
                boattail_length,
                base_diameter,
                center_of_gravity_calibers,
                meplat_diameter,
            } => {
                let geometry = Moore72Geometry::new(
                    Length::from_meters(*reference_diameter),
                    *nose_length,
                    *nose_end_slope,
                    *nose_volume,
                    *afterbody_length,
                    *boattail_length,
                    *base_diameter,
                    *center_of_gravity_calibers,
                )?;
                match meplat_diameter {
                    Some(diameter) => geometry.with_meplat_diameter(*diameter)?,
                    None => geometry,
                }
            }
        })
    }
}

/// A coefficient of the Moore 1972 estimator.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize)]
#[serde(rename_all = "camelCase")]
pub enum Moore72CoefficientInput {
    /// Lift force coefficient slope; needs a drag model.
    LiftForce,
    /// Overturning moment coefficient slope about the centre of gravity.
    OverturningMoment,
}

impl Moore72CoefficientInput {
    /// The core value.
    #[must_use]
    pub fn build(self) -> Moore72Coefficient {
        match self {
            Self::LiftForce => Moore72Coefficient::LiftForce,
            Self::OverturningMoment => Moore72Coefficient::OverturningMoment,
        }
    }
}

/// Options for building a coefficient table from a Moore 1972 estimate.
#[derive(Debug, Clone, PartialEq, Default, Deserialize)]
#[serde(rename_all = "camelCase", deny_unknown_fields)]
pub struct Moore72TableOptions {
    /// The projectile the trajectory is computed with, with its spin
    /// properties (mass and diameter); required for the lift force,
    /// whose drag is the projectile's own.
    #[serde(default)]
    pub projectile: Option<ProjectileInput>,
    /// The speed of sound, m/s; required for the lift force of a
    /// projectile with a velocity-banded ballistic coefficient.
    #[serde(default)]
    pub speed_of_sound: Option<f64>,
    /// The interpolation method.
    #[serde(default)]
    pub interpolation: InterpolationInput,
}
