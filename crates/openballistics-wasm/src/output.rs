// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Result objects returned to JavaScript, in SI units.

use alloc::vec::Vec;
use openballistics::atmosphere::Air;

use openballistics::drag::Interpolation;
use openballistics::effects::AerodynamicJump;
use openballistics::empirical::{MillerEstimate, MillerTwistEstimate};
use openballistics::estimation::moore72::{
    MACH_RANGE as MOORE72_MACH_RANGE, Moore72Estimate, Moore72Geometry, Moore72Node,
    Moore72Warning, SAMPLE_MACH_SPAN as MOORE72_SAMPLE_MACH_SPAN,
};
use openballistics::estimation::spin73::{
    Spin73Coefficient, Spin73Estimate, Spin73Node, Spin73ReportRow, Spin73Warning,
};
use openballistics::estimation::{
    Curvature, DragComponents, DragEstimate, DragEstimateWarning, MassProperties, Profile,
    ProfileSegment,
};
use openballistics::stability::{
    CoefficientOrigins, CoefficientTable, EpicyclicMode, LinearStability,
};
use openballistics::trajectory::{Lead, TrajectoryPoint, ZeroSolution};
use serde::Serialize;
use serde::ser::{Error as _, SerializeStruct, Serializer};

use crate::analysis::CoefficientName;
use crate::error::BindingError;
use crate::input::OriginValue;

/// Which coefficient tables behind a result are not the caller's own
/// numbers: an object with the lists `borrowed` and `estimated` of
/// coefficient names, and the list `fitted` of the coefficients whose
/// table a fit to observations has corrected. The three lists are always
/// present, and empty when every table is the caller's own and none is
/// fitted.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoefficientOriginsOutput(pub CoefficientOrigins);

impl Serialize for CoefficientOriginsOutput {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        let names = |kinds: &mut dyn Iterator<Item = _>| {
            kinds
                .map(|kind| {
                    CoefficientName::from_core(kind).ok_or_else(|| {
                        S::Error::custom("a coefficient this binding has no name for")
                    })
                })
                .collect::<Result<Vec<_>, _>>()
        };
        let mut object = serializer.serialize_struct("CoefficientOrigins", 3)?;
        object.serialize_field("borrowed", &names(&mut self.0.borrowed())?)?;
        object.serialize_field("estimated", &names(&mut self.0.estimated())?)?;
        object.serialize_field("fitted", &names(&mut self.0.fitted())?)?;
        object.end()
    }
}

/// One row of a trajectory table.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct TrajectoryPointOutput {
    /// Distance along the line of sight, m.
    pub range: f64,
    /// Horizontal distance from the muzzle, m.
    pub horizontal_range: f64,
    /// Time of flight, s.
    pub time: f64,
    /// Height above the muzzle, m.
    pub height: f64,
    /// Height above the line of sight, m.
    pub height_above_line_of_sight: f64,
    /// Horizontal deflection from the line of sight, m (positive right).
    pub windage: f64,
    /// Speed relative to the ground, m/s.
    pub velocity: f64,
    /// Speed relative to the air, m/s.
    pub airspeed: f64,
    /// Mach number.
    pub mach: f64,
    /// Kinetic energy, J, when the mass is known.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub energy: Option<f64>,
    /// Spin rate, rad/s, when it is integrated.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub spin_rate: Option<f64>,
    /// Gyroscopic stability factor, when available.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gyroscopic_stability: Option<f64>,
    /// Dynamic stability factor, when available.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dynamic_stability: Option<f64>,
    /// Yaw of repose (total angle of attack), rad, with the modified
    /// point-mass model.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub yaw_of_repose: Option<f64>,
    /// Vertical component of the yaw of repose, rad.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub yaw_of_repose_vertical: Option<f64>,
    /// Horizontal component of the yaw of repose, rad.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub yaw_of_repose_horizontal: Option<f64>,
    /// Total angle of attack, rad, with the six-degree-of-freedom model.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub angle_of_attack: Option<f64>,
    /// Vertical component of the angle of attack, rad.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub angle_of_attack_vertical: Option<f64>,
    /// Horizontal component of the angle of attack, rad.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub angle_of_attack_horizontal: Option<f64>,
    /// Unit axis vector (downrange, up, right).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub axis: Option<[f64; 3]>,
    /// Angular velocity relative to the earth (downrange, up, right), rad/s.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub angular_velocity: Option<[f64; 3]>,
    /// Largest |x·x − 1| of the axis vector so far.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub axis_length_error: Option<f64>,
    /// The coefficients whose table is borrowed and those whose table is
    /// estimated.
    pub coefficient_origins: CoefficientOriginsOutput,
}

impl From<&TrajectoryPoint> for TrajectoryPointOutput {
    fn from(p: &TrajectoryPoint) -> Self {
        Self {
            range: p.range.meters(),
            horizontal_range: p.horizontal_range.meters(),
            time: p.time.seconds(),
            height: p.height.meters(),
            height_above_line_of_sight: p.height_above_line_of_sight.meters(),
            windage: p.windage.meters(),
            velocity: p.velocity.meters_per_second(),
            airspeed: p.airspeed.meters_per_second(),
            mach: p.mach,
            energy: p.energy.map(|e| e.joules()),
            spin_rate: p.spin_rate.map(|w| w.radians_per_second()),
            gyroscopic_stability: p.gyroscopic_stability,
            dynamic_stability: p.dynamic_stability,
            yaw_of_repose: p.yaw_of_repose.map(|a| a.radians()),
            yaw_of_repose_vertical: p.yaw_of_repose_vertical.map(|a| a.radians()),
            yaw_of_repose_horizontal: p.yaw_of_repose_horizontal.map(|a| a.radians()),
            angle_of_attack: p.angle_of_attack.map(|a| a.radians()),
            angle_of_attack_vertical: p.angle_of_attack_vertical.map(|a| a.radians()),
            angle_of_attack_horizontal: p.angle_of_attack_horizontal.map(|a| a.radians()),
            axis: p.axis,
            angular_velocity: p.angular_velocity.map(|w| {
                [
                    w[0].radians_per_second(),
                    w[1].radians_per_second(),
                    w[2].radians_per_second(),
                ]
            }),
            axis_length_error: p.axis_length_error,
            coefficient_origins: CoefficientOriginsOutput(p.coefficient_origins),
        }
    }
}

/// Bore angles found by zeroing, rad.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ZeroSolutionOutput {
    /// Elevation of the bore relative to the line of sight, rad.
    pub elevation: f64,
    /// Windage angle of the bore relative to the line of sight, rad.
    pub windage: f64,
}

impl From<ZeroSolution> for ZeroSolutionOutput {
    fn from(z: ZeroSolution) -> Self {
        Self {
            elevation: z.elevation.radians(),
            windage: z.windage.radians(),
        }
    }
}

/// The lead on a moving target.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct LeadOutput {
    /// Windage angle of the bore that hits the moving target, rad.
    pub windage: f64,
    /// Lead angle, rad.
    pub angle: f64,
    /// Linear lead, m.
    pub distance: f64,
    /// Time of flight, s.
    pub time_of_flight: f64,
}

impl From<Lead> for LeadOutput {
    fn from(l: Lead) -> Self {
        Self {
            windage: l.windage.radians(),
            angle: l.angle.radians(),
            distance: l.distance.meters(),
            time_of_flight: l.time_of_flight.seconds(),
        }
    }
}

/// The state of the air at one altitude.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct AirOutput {
    /// Density, kg/m³.
    pub density: f64,
    /// Speed of sound, m/s.
    pub speed_of_sound: f64,
    /// Temperature, K.
    pub temperature: f64,
}

impl From<Air> for AirOutput {
    fn from(a: Air) -> Self {
        Self {
            density: a.density.kilograms_per_cubic_meter(),
            speed_of_sound: a.speed_of_sound.meters_per_second(),
            temperature: a.temperature.kelvin(),
        }
    }
}

/// One epicyclic mode: turning rate (rad per caliber) and damping
/// exponent (per caliber).
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct EpicyclicModeOutput {
    /// Turning rate φ′, rad per caliber.
    pub frequency: f64,
    /// Damping exponent λ, per caliber.
    pub damping: f64,
}

impl From<EpicyclicMode> for EpicyclicModeOutput {
    fn from(m: EpicyclicMode) -> Self {
        Self {
            frequency: m.frequency,
            damping: m.damping,
        }
    }
}

/// The linearized pitching and yawing motion at one state.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct LinearStabilityOutput {
    /// P.
    pub spin_term: f64,
    /// M.
    pub overturning_term: f64,
    /// H.
    pub damping_term: f64,
    /// T.
    pub magnus_lift_term: f64,
    /// S_g.
    pub gyroscopic_stability: f64,
    /// S_d.
    pub dynamic_stability: f64,
    /// The exact fast mode.
    pub fast_mode: EpicyclicModeOutput,
    /// The exact slow mode.
    pub slow_mode: EpicyclicModeOutput,
    /// The book's first-order fast mode, when P² > 4M.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub approximate_fast_mode: Option<EpicyclicModeOutput>,
    /// The book's first-order slow mode, when P² > 4M.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub approximate_slow_mode: Option<EpicyclicModeOutput>,
    /// McCoy's dynamic stability criterion.
    pub dynamically_stable: bool,
}

impl From<LinearStability> for LinearStabilityOutput {
    fn from(s: LinearStability) -> Self {
        let approximate = s.approximate_modes().ok();
        Self {
            spin_term: s.spin_term,
            overturning_term: s.overturning_term,
            damping_term: s.damping_term,
            magnus_lift_term: s.magnus_lift_term,
            gyroscopic_stability: s.gyroscopic_stability,
            dynamic_stability: s.dynamic_stability,
            fast_mode: s.fast_mode.into(),
            slow_mode: s.slow_mode.into(),
            approximate_fast_mode: approximate.map(|(f, _)| f.into()),
            approximate_slow_mode: approximate.map(|(_, sl)| sl.into()),
            dynamically_stable: s.is_dynamically_stable(),
        }
    }
}

/// The aerodynamic jump, rad.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct AerodynamicJumpOutput {
    /// Vertical deflection, rad (positive up).
    pub vertical: f64,
    /// Horizontal deflection, rad (positive right).
    pub horizontal: f64,
}

impl From<AerodynamicJump> for AerodynamicJumpOutput {
    fn from(j: AerodynamicJump) -> Self {
        Self {
            vertical: j.vertical.radians(),
            horizontal: j.horizontal.radians(),
        }
    }
}

/// A stability factor estimated by Miller's empirical rule.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct MillerEstimateOutput {
    /// The estimated gyroscopic stability factor at the muzzle.
    pub value: f64,
    /// Whether the bullet's length is outside the tested cases.
    pub length_outside_tested_range: bool,
    /// Whether the muzzle velocity is outside the tested cases.
    pub velocity_outside_tested_range: bool,
    /// Whether the form for plastic-tipped bullets was used.
    pub plastic_tip_form: bool,
}

impl From<MillerEstimate> for MillerEstimateOutput {
    fn from(e: MillerEstimate) -> Self {
        Self {
            value: e.value(),
            length_outside_tested_range: e.length_outside_tested_range(),
            velocity_outside_tested_range: e.velocity_outside_tested_range(),
            plastic_tip_form: e.plastic_tip_form(),
        }
    }
}

/// A rifling twist as returned to JavaScript.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct TwistOutput {
    /// Length per turn, m.
    pub length: f64,
    /// `"right"` or `"left"`.
    pub direction: &'static str,
}

/// A twist estimated by Miller's empirical rule.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct MillerTwistEstimateOutput {
    /// The estimated twist.
    pub twist: TwistOutput,
    /// Whether the bullet's length is outside the tested cases.
    pub length_outside_tested_range: bool,
    /// Whether the muzzle velocity is outside the tested cases.
    pub velocity_outside_tested_range: bool,
    /// Whether the form for plastic-tipped bullets was used.
    pub plastic_tip_form: bool,
}

impl From<MillerTwistEstimate> for MillerTwistEstimateOutput {
    fn from(e: MillerTwistEstimate) -> Self {
        let twist = e.twist();
        Self {
            twist: TwistOutput {
                length: twist.length().meters(),
                direction: if twist.is_right_hand() {
                    "right"
                } else {
                    "left"
                },
            },
            length_outside_tested_range: e.length_outside_tested_range(),
            velocity_outside_tested_range: e.velocity_outside_tested_range(),
            plastic_tip_form: e.plastic_tip_form(),
        }
    }
}

/// The drag estimate at one Mach number.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct DragComponentsOutput {
    /// Mach number.
    pub mach: f64,
    /// Total zero-yaw drag coefficient.
    pub total: f64,
    /// Head (nose) pressure drag, including the meplat.
    pub head: f64,
    /// Skin-friction drag.
    pub skin_friction: f64,
    /// Rotating-band drag.
    pub rotating_band: f64,
    /// Boattail (or flare) drag.
    pub boattail: f64,
    /// Base drag.
    pub base: f64,
    /// Base pressure over free-stream static pressure.
    pub base_pressure_ratio: f64,
}

impl From<&DragComponents> for DragComponentsOutput {
    fn from(c: &DragComponents) -> Self {
        Self {
            mach: c.mach,
            total: c.total,
            head: c.head,
            skin_friction: c.skin_friction,
            rotating_band: c.rotating_band,
            boattail: c.boattail,
            base: c.base,
            base_pressure_ratio: c.base_pressure_ratio,
        }
    }
}

/// A drag estimate: the components at each Mach number and the warnings.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct DragEstimateOutput {
    /// The estimate at each requested Mach number.
    pub components: Vec<DragComponentsOutput>,
    /// Warnings: `noseTooShortOrBlunt`, `boattailTooLongOrSteep`, or
    /// `other` for a kind added to the core after this binding.
    pub warnings: Vec<&'static str>,
    /// The open interval of Mach numbers left out, `[min, max]`.
    pub unverified_mach_band: [f64; 2],
}

impl From<&DragEstimate> for DragEstimateOutput {
    fn from(e: &DragEstimate) -> Self {
        Self {
            components: e
                .components()
                .iter()
                .map(DragComponentsOutput::from)
                .collect(),
            warnings: e
                .warnings()
                .iter()
                .map(|w| match w {
                    DragEstimateWarning::NoseTooShortOrBlunt => "noseTooShortOrBlunt",
                    DragEstimateWarning::BoattailTooLongOrSteep => "boattailTooLongOrSteep",
                    _ => "other",
                })
                .collect(),
            unverified_mach_band: {
                let (min, max) = e.unverified_mach_band();
                [min, max]
            },
        }
    }
}

/// A drag table built from a drag estimate, in the shape of the `table`
/// drag model input.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct DragTableOutput {
    /// Always `table`.
    pub kind: &'static str,
    /// The `[mach, dragCoefficient]` points.
    pub points: Vec<(f64, f64)>,
    /// `monotoneCubic` or `linear`.
    pub interpolation: &'static str,
}

/// The mass properties of a body, in SI units.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct MassPropertiesOutput {
    /// Mass, kg.
    pub mass: f64,
    /// Volume of material, m³.
    pub volume: f64,
    /// Axial coordinate of the centre of gravity, m.
    pub center_of_gravity: f64,
    /// Distance of the centre of gravity ahead of the base, m.
    pub center_of_gravity_from_base: f64,
    /// Axial moment of inertia, kg·m².
    pub axial_moment_of_inertia: f64,
    /// Transverse moment of inertia about the centre of gravity, kg·m².
    pub transverse_moment_of_inertia: f64,
}

impl From<&MassProperties> for MassPropertiesOutput {
    fn from(p: &MassProperties) -> Self {
        Self {
            mass: p.mass().kilograms(),
            volume: p.volume().cubic_meters(),
            center_of_gravity: p.center_of_gravity().meters(),
            center_of_gravity_from_base: p.center_of_gravity_from_base().meters(),
            axial_moment_of_inertia: p.axial_moment_of_inertia().kilogram_square_meters(),
            transverse_moment_of_inertia: p.transverse_moment_of_inertia().kilogram_square_meters(),
        }
    }
}

/// A point of a profile, m.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ProfilePointOutput {
    /// Axial coordinate, m.
    pub x: f64,
    /// Radius, m.
    pub radius: f64,
}

/// A segment of a profile, in the shape of the profile input.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ProfileSegmentOutput {
    /// `line` or `arc`.
    pub kind: &'static str,
    /// Axial coordinate of the end point, m.
    pub x: f64,
    /// Radius at the end point, m.
    pub radius: f64,
    /// Radius of an arc, m.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub arc_radius: Option<f64>,
    /// `convex` or `concave`, for an arc.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub curvature: Option<&'static str>,
}

/// A profile, in the shape of the profile input.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct ProfileOutput {
    /// The start point.
    pub start: ProfilePointOutput,
    /// The segments.
    pub segments: Vec<ProfileSegmentOutput>,
}

impl TryFrom<&Profile> for ProfileOutput {
    type Error = BindingError;

    /// Fails, without inventing values, for a segment kind added to the
    /// core after this binding was written.
    fn try_from(profile: &Profile) -> Result<Self, BindingError> {
        let segments = profile
            .segments()
            .iter()
            .map(|segment| match *segment {
                ProfileSegment::Line { x, radius } => Ok(ProfileSegmentOutput {
                    kind: "line",
                    x: x.meters(),
                    radius: radius.meters(),
                    arc_radius: None,
                    curvature: None,
                }),
                ProfileSegment::Arc {
                    x,
                    radius,
                    arc_radius,
                    curvature,
                } => Ok(ProfileSegmentOutput {
                    kind: "arc",
                    x: x.meters(),
                    radius: radius.meters(),
                    arc_radius: Some(arc_radius.meters()),
                    curvature: Some(match curvature {
                        Curvature::Convex => "convex",
                        Curvature::Concave => "concave",
                    }),
                }),
                _ => Err(BindingError::Unsupported(
                    "a profile segment that is neither a line nor an arc",
                )),
            })
            .collect::<Result<Vec<_>, _>>()?;
        Ok(Self {
            start: ProfilePointOutput {
                x: profile.start_x().meters(),
                radius: profile.start_radius().meters(),
            },
            segments,
        })
    }
}

/// The SPIN-73 estimate at one Mach number, in the library's conventions.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Spin73NodeOutput {
    /// Mach number.
    pub mach: f64,
    /// Spin damping moment coefficient.
    pub spin_damping: f64,
    /// Magnus force coefficient.
    pub magnus_force: f64,
    /// Magnus centre of pressure, calibres aft of the nose tip; `null`
    /// where not provided.
    pub magnus_center_of_pressure: Option<f64>,
    /// Magnus moment coefficient at small yaw; `null` where not provided.
    pub magnus_moment: Option<f64>,
    /// Pitch damping moment coefficient sum; `null` where not provided.
    pub pitch_damping: Option<f64>,
}

impl From<&Spin73Node> for Spin73NodeOutput {
    fn from(n: &Spin73Node) -> Self {
        Self {
            mach: n.mach,
            spin_damping: n.spin_damping,
            magnus_force: n.magnus_force,
            magnus_center_of_pressure: n.magnus_center_of_pressure,
            magnus_moment: n.magnus_moment,
            pitch_damping: n.pitch_damping,
        }
    }
}

/// The SPIN-73 estimate at one Mach number in the report's normalisation,
/// under the report's column names.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Spin73ReportRowOutput {
    /// Mach number.
    pub mach: f64,
    /// Magnus force coefficient `CYPA`.
    pub cypa: f64,
    /// Magnus centre of pressure `CPF`; `null` where not provided.
    pub cpf: Option<f64>,
    /// Magnus moment coefficient `CNPA`; `null` where not provided.
    pub cnpa: Option<f64>,
    /// Damping moment coefficient `CMQ`; `null` where not provided.
    pub cmq: Option<f64>,
    /// Spin deceleration coefficient `CLP`.
    pub clp: f64,
}

impl From<&Spin73ReportRow> for Spin73ReportRowOutput {
    fn from(r: &Spin73ReportRow) -> Self {
        Self {
            mach: r.mach,
            cypa: r.cypa,
            cpf: r.cpf,
            cnpa: r.cnpa,
            cmq: r.cmq,
            clp: r.clp,
        }
    }
}

/// The closed Mach intervals `[min, max]` over which each SPIN-73
/// coefficient is provided.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Spin73MachRangesOutput {
    /// Spin damping moment coefficient.
    pub spin_damping: Vec<(f64, f64)>,
    /// Magnus force coefficient.
    pub magnus_force: Vec<(f64, f64)>,
    /// Magnus moment coefficient.
    pub magnus_moment: Vec<(f64, f64)>,
    /// Pitch damping moment coefficient sum.
    pub pitch_damping: Vec<(f64, f64)>,
}

/// A SPIN-73 estimate.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Spin73EstimateOutput {
    /// The estimate at each of the 17 Mach numbers.
    pub nodes: Vec<Spin73NodeOutput>,
    /// The same in the report's normalisation.
    pub report_rows: Vec<Spin73ReportRowOutput>,
    /// Warnings: `caliberOutsideComparisons`, `lengthOutsideComparisons`,
    /// `noseOutsideComparisons`, `boattailOutsideComparisons`,
    /// `meplatOutsideComparisons`, `bandOutsideComparisons`, or `other`
    /// for a kind added to the core after this binding.
    pub warnings: Vec<&'static str>,
    /// Whether there is no warning.
    pub within_comparison_ranges: bool,
    /// Where each coefficient is provided.
    pub available_mach_ranges: Spin73MachRangesOutput,
}

impl From<&Spin73Estimate> for Spin73EstimateOutput {
    fn from(e: &Spin73Estimate) -> Self {
        Self {
            nodes: e.nodes().iter().map(Spin73NodeOutput::from).collect(),
            report_rows: e
                .report_rows()
                .iter()
                .map(Spin73ReportRowOutput::from)
                .collect(),
            warnings: e
                .warnings()
                .iter()
                .map(|w| match w {
                    Spin73Warning::CaliberOutsideComparisons => "caliberOutsideComparisons",
                    Spin73Warning::LengthOutsideComparisons => "lengthOutsideComparisons",
                    Spin73Warning::NoseOutsideComparisons => "noseOutsideComparisons",
                    Spin73Warning::BoattailOutsideComparisons => "boattailOutsideComparisons",
                    Spin73Warning::MeplatOutsideComparisons => "meplatOutsideComparisons",
                    Spin73Warning::BandOutsideComparisons => "bandOutsideComparisons",
                    _ => "other",
                })
                .collect(),
            within_comparison_ranges: e.within_comparison_ranges(),
            available_mach_ranges: Spin73MachRangesOutput {
                spin_damping: e.available_mach_ranges(Spin73Coefficient::SpinDamping),
                magnus_force: e.available_mach_ranges(Spin73Coefficient::MagnusForce),
                magnus_moment: e.available_mach_ranges(Spin73Coefficient::MagnusMoment),
                pitch_damping: e.available_mach_ranges(Spin73Coefficient::PitchDamping),
            },
        }
    }
}

/// A coefficient table in the shape of the coefficient table input.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Spin73CoefficientTableOutput {
    /// The `[mach, coefficient]` points.
    pub points: Vec<(f64, f64)>,
    /// `monotoneCubic` or `linear`.
    pub interpolation: &'static str,
    /// Where the numbers come from; left out for the caller's own.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub origin: Option<OriginValue>,
    /// Whether a fit to observations has corrected the table; left out
    /// when not.
    #[serde(skip_serializing_if = "core::ops::Not::not")]
    pub fitted: bool,
}

impl Spin73CoefficientTableOutput {
    /// The object for a core table: its points, its interpolation, its
    /// origin and whether it is fitted.
    ///
    /// # Errors
    ///
    /// [`BindingError::Unsupported`] for an interpolation or an origin
    /// added to the core after this binding was written.
    pub fn from_core(table: &CoefficientTable) -> Result<Self, BindingError> {
        Ok(Self {
            points: table.points().collect(),
            interpolation: match table.interpolation() {
                Interpolation::MonotoneCubic => "monotoneCubic",
                Interpolation::Linear => "linear",
                _ => return Err(BindingError::Unsupported("interpolation method")),
            },
            origin: OriginValue::of_table(table)?,
            fitted: table.is_fitted(),
        })
    }
}

/// The Moore 1972 estimate at one Mach number.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Moore72NodeOutput {
    /// Mach number.
    pub mach: f64,
    /// Normal-force coefficient slope.
    pub normal_force_slope: f64,
    /// Centre of pressure, calibres aft of the meplat face.
    pub center_of_pressure: f64,
    /// Pitching-moment coefficient slope about the meplat face.
    pub pitching_moment_slope_about_nose: f64,
    /// Overturning moment coefficient slope about the centre of gravity.
    pub overturning_moment_slope: f64,
    /// Nose term of the normal-force slope.
    pub nose_normal_force_slope: f64,
    /// Afterbody term of the normal-force slope.
    pub afterbody_normal_force_slope: f64,
    /// Boattail term of the normal-force slope.
    pub boattail_normal_force_slope: f64,
    /// Whether the Mach number is within the report's sample output.
    pub within_sample_mach_span: bool,
}

impl From<&Moore72Node> for Moore72NodeOutput {
    fn from(n: &Moore72Node) -> Self {
        Self {
            mach: n.mach,
            normal_force_slope: n.normal_force_slope,
            center_of_pressure: n.center_of_pressure,
            pitching_moment_slope_about_nose: n.pitching_moment_slope_about_nose,
            overturning_moment_slope: n.overturning_moment_slope,
            nose_normal_force_slope: n.nose_normal_force_slope,
            afterbody_normal_force_slope: n.afterbody_normal_force_slope,
            boattail_normal_force_slope: n.boattail_normal_force_slope,
            within_sample_mach_span: n.within_sample_mach_span,
        }
    }
}

/// A warning of a Moore 1972 estimate, with the values it concerns.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(
    tag = "kind",
    rename_all = "camelCase",
    rename_all_fields = "camelCase"
)]
pub enum Moore72WarningOutput {
    /// The boattail is steeper than the method credits.
    BoattailAngleLimited {
        /// The slope of the boattail as given.
        given_slope: f64,
        /// The slope used.
        used_slope: f64,
    },
    /// The nose is shorter than 1.5 calibres.
    NoseShorterThanFitted {
        /// Nose length, calibres.
        nose_length: f64,
    },
    /// The meplat is wider than 0.5 calibre.
    MeplatLargerThanFitted {
        /// Meplat diameter, calibres.
        meplat_diameter: f64,
    },
    /// The afterbody is longer than 7 calibres.
    AfterbodyBeyondFigure {
        /// Afterbody length, calibres.
        afterbody_length: f64,
    },
    /// Raised by every estimate: nothing printed checks the port above
    /// Mach `above`.
    AboveSampleMachSpan {
        /// Upper end of the report's sample output.
        above: f64,
        /// Upper end of the estimator's Mach range.
        to: f64,
    },
    /// A kind added to the core after this binding.
    Other {},
}

impl From<&Moore72Warning> for Moore72WarningOutput {
    fn from(w: &Moore72Warning) -> Self {
        match *w {
            Moore72Warning::BoattailAngleLimited {
                given_slope,
                used_slope,
            } => Self::BoattailAngleLimited {
                given_slope,
                used_slope,
            },
            Moore72Warning::NoseShorterThanFitted { nose_length } => {
                Self::NoseShorterThanFitted { nose_length }
            }
            Moore72Warning::MeplatLargerThanFitted { meplat_diameter } => {
                Self::MeplatLargerThanFitted { meplat_diameter }
            }
            Moore72Warning::AfterbodyBeyondFigure { afterbody_length } => {
                Self::AfterbodyBeyondFigure { afterbody_length }
            }
            Moore72Warning::AboveSampleMachSpan { above, to } => {
                Self::AboveSampleMachSpan { above, to }
            }
            _ => Self::Other {},
        }
    }
}

/// The body as the Moore 1972 estimator reads it; lengths in calibres.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Moore72GeometryOutput {
    /// Reference diameter, m.
    pub reference_diameter: f64,
    /// Total length.
    pub total_length: f64,
    /// Nose length.
    pub nose_length: f64,
    /// Slope of the profile at the aft end of the nose.
    pub nose_end_slope: f64,
    /// Nose volume, cubic calibres.
    pub nose_volume: f64,
    /// Afterbody length.
    pub afterbody_length: f64,
    /// Boattail length.
    pub boattail_length: f64,
    /// Base diameter as given.
    pub base_diameter: f64,
    /// Slope of the boattail as given.
    pub boattail_slope: f64,
    /// Base diameter after the listing's effective-boattail rule.
    pub effective_base_diameter: f64,
    /// Boattail slope after that rule.
    pub effective_boattail_slope: f64,
    /// Centre of gravity, calibres aft of the meplat face.
    pub center_of_gravity: f64,
    /// Meplat diameter; `null` if not stated.
    pub meplat_diameter: Option<f64>,
}

impl From<&Moore72Geometry> for Moore72GeometryOutput {
    fn from(g: &Moore72Geometry) -> Self {
        Self {
            reference_diameter: g.reference_diameter().meters(),
            total_length: g.total_length(),
            nose_length: g.nose_length(),
            nose_end_slope: g.nose_end_slope(),
            nose_volume: g.nose_volume(),
            afterbody_length: g.afterbody_length(),
            boattail_length: g.boattail_length(),
            base_diameter: g.base_diameter(),
            boattail_slope: g.boattail_slope(),
            effective_base_diameter: g.effective_base_diameter(),
            effective_boattail_slope: g.effective_boattail_slope(),
            center_of_gravity: g.center_of_gravity(),
            meplat_diameter: g.meplat_diameter(),
        }
    }
}

/// A Moore 1972 estimate.
#[derive(Debug, Clone, PartialEq, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct Moore72EstimateOutput {
    /// The body as the estimator reads it.
    pub geometry: Moore72GeometryOutput,
    /// The estimate at each Mach number of the grid.
    pub nodes: Vec<Moore72NodeOutput>,
    /// The warnings; never empty.
    pub warnings: Vec<Moore72WarningOutput>,
    /// The closed Mach interval of the estimator.
    pub mach_range: (f64, f64),
    /// The closed Mach interval of the report's sample output.
    pub sample_mach_span: (f64, f64),
}

impl From<&Moore72Estimate> for Moore72EstimateOutput {
    fn from(e: &Moore72Estimate) -> Self {
        Self {
            geometry: e.geometry().into(),
            nodes: e.nodes().iter().map(Moore72NodeOutput::from).collect(),
            warnings: e
                .warnings()
                .iter()
                .map(Moore72WarningOutput::from)
                .collect(),
            mach_range: MOORE72_MACH_RANGE,
            sample_mach_span: MOORE72_SAMPLE_MACH_SPAN,
        }
    }
}
