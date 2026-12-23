// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Input and result objects. Every number is in SI units: metres, seconds,
// kilograms, radians, kelvin, pascals, m/s, kg/m³ and kg/m². Use the
// `units` helpers to convert from customary units.

/** A `[x, y]` pair. */
export type Pair = readonly [number, number];

/** How a drag table interpolates between its points. */
export type Interpolation =
  /**
   * Piecewise cubic Hermite with shape-preserving slopes (the default):
   * continuous slope, no overshoot.
   */
  | "monotoneCubic"
  /** Straight lines between points. */
  | "linear";

/**
 * A drag model: the zero-yaw drag coefficient as a function of Mach number.
 *
 * - `table`: a C_D-versus-Mach table of `[mach, dragCoefficient]` points
 *   with Mach numbers finite, non-negative and strictly increasing (at
 *   least two points). The table is never extrapolated: a Mach number
 *   outside it is an {@link OutOfRangeError}.
 * - `constant`: the same drag coefficient at every Mach number.
 * - `g1`: the G1 standard drag function (Projectile Type 1, the Gâvre
 *   function), for the usual G1 ballistic coefficient. Evaluated from all
 *   2947 printed values of Table Ia, "Log G(v)", of the US Army Ordnance
 *   Department's *Exterior Ballistic Tables Based on Numerical Integration*,
 *   Vol. I, War Department Document No. 1107 (1924), with log G interpolated
 *   by a shape-preserving cubic in ln(v²/100) (continuous slope), the speed
 *   of sound 1120.27 ft/s and the standard density 1.2034 kg/m³. Agrees with
 *   the G1 column of McCoy's Table 6.1 within 0.00056 from Mach 0.5 to 4.0.
 *   Defined from Mach 10/341.458… ≈ 0.0293 to ≈ 5.312 (v from 10 to about
 *   1813.8 m/s); above 1200 m/s (Mach 3.514) the 1924 values are the table
 *   authors' extrapolation, used as printed. Above Mach 0.207 it differs from
 *   linear interpolation by at most 6.6e-5 relative, within the rounding of
 *   the printed values.
 * - `g2`, `g5`, `g6`, `g7`, `g8` (experimental): the G2, G5, G6, G7 and G8
 *   standard drag functions (Projectile Types 2, 5, 6, 7 and 8), for
 *   ballistic coefficients referenced to them. The tables are the BRL
 *   standard drag functions as distributed by JBM Ballistics
 *   (jbmballistics.com), who state that they obtained them from BRL; they
 *   have not been checked against the original BRL table files, which are
 *   not publicly available. They agree with McCoy's Table 6.1 at its 22
 *   Mach numbers to its printed three decimals. All points are used as
 *   distributed (85, 76, 79, 84 and 78 points, C_D to four decimals),
 *   interpolated in Mach number by a shape-preserving cubic (continuous
 *   slope). Defined from Mach 0 to 5. May change if the BRL tables become
 *   available.
 * - `ingalls`: the Ingalls drag function, the drag of the standard
 *   projectile of the Ingalls ballistic tables (J. M. Ingalls, *Ingalls'
 *   Ballistic Tables*, Artillery Circular M, revised 1917, p. IV), from its
 *   seven-zone retardation law R = A vⁿ with the Army Standard Metro density
 *   0.075126 lb/ft³ and speed of sound 1120.27 ft/s printed by D. G. Miller
 *   (UCRL-52755). The circular states no density; Miller also quotes
 *   0.075283 lb/ft³ as the Ingalls standard density, which would miss
 *   McCoy's Table 6.1 by up to 0.0016, whereas the Standard Metro values
 *   reproduce it to three decimals up to Mach 3.0. Applied in Mach
 *   similarity. Defined from Mach 0 to 3600/1120.27 ≈ 3.2135;
 *   discontinuous by up to 0.46 % at the zone boundaries, as printed.
 * - `smallSphere`: D. G. Miller's drag function for spheres 0.3 to
 *   1 in. in diameter (UCRL-52755, 1979, Table 1), ten linear segments
 *   C_D = a + b v. Defined from Mach 1/1120.27 to 4481.1/1120.27 ≈ 4.0.
 *   Not the same function as McCoy's G_SP.
 *
 * Outside a model's Mach range the drag coefficient is an
 * {@link OutOfRangeError}.
 */
export type DragModel =
  | {
      readonly kind: "table";
      /** `[mach, dragCoefficient]` points. */
      readonly points: readonly Pair[];
      /** Interpolation method; default `"monotoneCubic"`. */
      readonly interpolation?: Interpolation;
    }
  | {
      readonly kind: "constant";
      /** The drag coefficient (dimensionless, finite and non-negative). */
      readonly dragCoefficient: number;
    }
  | { readonly kind: "g1" }
  | { readonly kind: "g2" }
  | { readonly kind: "g5" }
  | { readonly kind: "g6" }
  | { readonly kind: "g7" }
  | { readonly kind: "g8" }
  | { readonly kind: "ingalls" }
  | { readonly kind: "smallSphere" };

/**
 * A ballistic coefficient C = m / (i d²) referenced to the drag model, in
 * kg/m² (use `units.fromPoundsPerSquareInch` for published lb/in² values).
 * Give exactly one of `value` or `bands`.
 */
export type BallisticCoefficient =
  | {
      /** A single value used at every speed, kg/m². */
      readonly value: number;
      readonly bands?: undefined;
    }
  | {
      readonly value?: undefined;
      /**
       * `[lowerSpeed (m/s), value (kg/m²)]` bands. The first lower speed
       * must be zero and the speeds strictly increasing; each band applies
       * from its lower speed (relative to the air) up to the next band's.
       */
      readonly bands: readonly Pair[];
    };

/**
 * A tabulated aerodynamic coefficient versus Mach number: `[mach,
 * coefficient]` points with Mach numbers finite, non-negative and strictly
 * increasing (at least two points). Values may have either sign. The table
 * is never extrapolated: a Mach number outside it is an
 * {@link OutOfRangeError}.
 */
export interface CoefficientTable {
  /** `[mach, coefficient]` points. */
  readonly points: readonly Pair[];
  /** Interpolation method; default `"monotoneCubic"`. */
  readonly interpolation?: Interpolation;
  /**
   * Where the numbers come from; absent for your own. The tables this
   * package returns carry it, so keep it when passing such a table on.
   * Experimental.
   */
  readonly origin?: CoefficientOrigin;
  /**
   * `true` on a table that a fit of this library to observations has
   * corrected ({@link correctedSpinProperties}); absent otherwise. It is
   * independent of `origin`: a borrowed table that was corrected is still
   * borrowed, and is fitted in addition. Keep it when passing such a table
   * on. Experimental.
   */
  readonly fitted?: boolean;
}

/**
 * Where the numbers of a coefficient table come from. Experimental.
 *
 * - `given`: the caller's own numbers (the same as leaving `origin` out).
 * - `estimated`: the estimate of a method of this library
 *   ({@link spin73CoefficientTable}, {@link moore72CoefficientTable}).
 * - `borrowed`: measured on another projectile, named by `reference`, and
 *   taken over ({@link borrowCoefficients}).
 *
 * The mark records what a function of this library did, and the results
 * that carry a record repeat it ({@link CoefficientOrigins}). It
 * cannot record what you do with the numbers: a table built again from
 * the points alone is your own. It is not a measure of quality.
 */
export type CoefficientOrigin =
  | { readonly kind: "given" }
  | { readonly kind: "estimated"; readonly method: "spin73" | "moore72" }
  | { readonly kind: "borrowed"; readonly reference: string };

/**
 * Which coefficient tables behind a result are not the caller's own
 * numbers. The lists `borrowed` and `estimated` are always present, and
 * empty when every table of the projectile's spin properties is the
 * caller's own. A table is listed whether or not the selected model reads
 * it. Experimental.
 *
 * `fitted` lists the coefficients whose table a fit to observations has
 * corrected ({@link correctedSpinProperties}). It is always present too,
 * and empty when no table is fitted, so `origins.fitted.includes(name)`
 * needs no guard. A coefficient listed there is also listed as borrowed
 * or estimated if its table was.
 *
 * Three results carry it: {@link TrajectoryPoint},
 * {@link MonteCarloResult} and {@link ErrorBudget}. Results that are plain
 * numbers (a zero, zero ranges, a lead, a truing fit, sensitivities, a
 * nominal impact) do not: call {@link coefficientOrigins} with the shot.
 */
export interface CoefficientOrigins {
  /** The coefficients whose table is borrowed from another projectile. */
  readonly borrowed: readonly CoefficientName[];
  /** The coefficients whose table is an estimate of this library. */
  readonly estimated: readonly CoefficientName[];
  /**
   * The coefficients whose table a fit to observations has corrected;
   * empty when there is none.
   */
  readonly fitted: readonly CoefficientName[];
}

/**
 * A coefficient tabulated against Mach number and total angle of attack
 * α_t, such as the Magnus moment coefficient C_Mpα(M, α_t²) of McCoy Ch. 9,
 * Appendix A. One row per Mach number (finite, non-negative, strictly
 * increasing, at least two rows); each row has `[α_t (rad), coefficient]`
 * points, at least two, the first at α_t = 0, strictly increasing and at
 * most π/2. Linear in α_t² within a row and linear in Mach between rows;
 * never extrapolated (an {@link OutOfRangeError}).
 */
export interface YawCoefficientTable {
  readonly rows: readonly {
    /** Mach number. */
    readonly mach: number;
    /** `[totalAngleOfAttack (rad), coefficient]` points. */
    readonly points: readonly Pair[];
  }[];
}

/** A rifling twist: barrel length per turn and direction. */
export interface Twist {
  /** Length of barrel per turn, m. */
  readonly length: number;
  /** `"right"` (clockwise seen from behind) or `"left"`. */
  readonly direction: "right" | "left";
}

/**
 * The physical properties and aerodynamic coefficients of a spinning
 * projectile, for the spin rate and stability factors reported along the
 * path and for the aerodynamic jump (R. L. McCoy, *Modern Exterior
 * Ballistics*, Ch. 10 and 12). Coefficients follow the aeroballistic
 * convention: `overturningMoment` positive when destabilizing,
 * `pitchDamping` (C_Mq + C_Mα̇) negative when it damps.
 *
 * Each calculation needs some of the tables: spin decay `spinDamping`;
 * gyroscopic stability also `overturningMoment`; dynamic stability
 * `liftForce`, `pitchDamping` and `magnusMoment`; aerodynamic jump
 * `liftForce` and `overturningMoment`; the modified point-mass model
 * (see {@link Model}) `spinDamping`, `liftForce` and `overturningMoment`,
 * plus `magnusForce` for the `lieskeReiter` and `bradley` yaw of repose and
 * `magnusMoment` (or `yawDependentMagnusMoment`) for `lieskeReiter`. The
 * yaw dependence of drag, overturning moment and Magnus moment is optional.
 * The six-degree-of-freedom model needs `spinDamping`, `liftForce`,
 * `magnusForce`, `pitchDampingForce`, `yawDrag`, `overturningMoment`,
 * `overturningMomentYawTerm`, `pitchDamping` and `magnusMoment` (or
 * `yawDependentMagnusMoment`); a table of zeros neglects a term.
 *
 * Tables should span the flight's Mach numbers and are never
 * extrapolated. `spinDamping` enters the integrated state, so a flight
 * that leaves it fails with an {@link OutOfRangeError}; where another table
 * does not cover the Mach number, the stability factor it feeds is simply
 * absent at that point.
 */
export interface SpinProperties {
  /** Mass, kg. */
  readonly mass: number;
  /** Reference diameter, m. */
  readonly diameter: number;
  /** Axial moment of inertia I_x, kg·m². */
  readonly axialMomentOfInertia: number;
  /** Transverse moment of inertia I_y, kg·m². */
  readonly transverseMomentOfInertia: number;
  /** The rifling twist. */
  readonly twist: Twist;
  /** Spin damping moment coefficient C_lp. */
  readonly spinDamping?: CoefficientTable;
  /** Overturning moment coefficient C_Mα. */
  readonly overturningMoment?: CoefficientTable;
  /** Lift force coefficient C_Lα. */
  readonly liftForce?: CoefficientTable;
  /** Pitch damping moment coefficient sum C_Mq + C_Mα̇. */
  readonly pitchDamping?: CoefficientTable;
  /** Magnus moment coefficient C_Mpα (zero-yaw). */
  readonly magnusMoment?: CoefficientTable;
  /** Magnus force coefficient C_Npα (modified point-mass model). */
  readonly magnusForce?: CoefficientTable;
  /**
   * Yaw drag coefficient C_Dδ²: the drag coefficient at a total angle of
   * attack α_t is C_D0 + C_Dδ² sin²α_t (modified point-mass model).
   */
  readonly yawDrag?: CoefficientTable;
  /**
   * Yaw term C_Mα2 of the overturning moment: C_Mα = C_Mα0 + C_Mα2 sin²α_t
   * (modified point-mass model).
   */
  readonly overturningMomentYawTerm?: CoefficientTable;
  /**
   * Magnus moment coefficient versus Mach number and total angle of attack;
   * used by the modified point-mass model in place of `magnusMoment`.
   */
  readonly yawDependentMagnusMoment?: YawCoefficientTable;
  /**
   * Pitch damping force coefficient sum C_Nq + C_Nα̇ (six-degree-of-freedom
   * model, which requires it; a table of zeros neglects it).
   */
  readonly pitchDampingForce?: CoefficientTable;
}

/**
 * A projectile for the point-mass model: a drag model and either a
 * ballistic coefficient (with an optional mass, used only for energy), or
 * a mass, reference diameter and form factor from which the ballistic
 * coefficient m / (i d²) is computed. Optionally its spin properties.
 */
export type Projectile =
  | {
      readonly drag: DragModel;
      readonly ballisticCoefficient: BallisticCoefficient;
      /** Mass, kg. Optional; when given, results include kinetic energy. */
      readonly mass?: number;
      readonly diameter?: undefined;
      readonly formFactor?: undefined;
      /** Spin properties, for spin, stability and aerodynamic jump. */
      readonly spin?: SpinProperties;
    }
  | {
      readonly drag: DragModel;
      readonly ballisticCoefficient?: undefined;
      /** Mass, kg. */
      readonly mass: number;
      /** Reference diameter, m. */
      readonly diameter: number;
      /**
       * Form factor relative to the drag model (1 when the drag model is
       * the projectile's own drag curve).
       */
      readonly formFactor: number;
      /** Spin properties, for spin, stability and aerodynamic jump. */
      readonly spin?: SpinProperties;
    };

/**
 * An atmosphere model: air density, speed of sound and temperature as
 * functions of altitude. They are evaluated at every step along the path.
 *
 * - `standard`: the U.S. Standard Atmosphere, 1976 (identical to the ICAO
 *   standard atmosphere up to 32 km), valid from −5 km to 80 km.
 * - `site`: measured station conditions at the firing site, with moist-air
 *   density from the CIPM-2007 equation, the standard 6.5 K/km lapse above
 *   the site and hydrostatic pressure. Give exactly one of
 *   `relativeHumidity` or `dewPoint`. Set the shot's `muzzleAltitude` to
 *   the site altitude.
 * - `siteFromDensityAltitude`: a dry site atmosphere whose density equals
 *   the standard density at `densityAltitude`.
 * - `armyStandardMetro`: the Army Standard Metro atmosphere (78 % relative
 *   humidity). With no site fields it is the sea-level standard; with
 *   `temperature` and `pressure` (and optionally `altitude`, default 0) it
 *   is anchored at that site.
 * - `uniform`: the same air at every altitude (an idealised model; density
 *   0 is a vacuum).
 */
export type Atmosphere =
  | { readonly kind: "standard" }
  | {
      readonly kind: "site";
      /** Site altitude above mean sea level, m. */
      readonly altitude: number;
      /** Station (absolute) pressure, Pa. */
      readonly pressure: number;
      /** Air temperature, K. */
      readonly temperature: number;
      /** Relative humidity as a fraction from 0 to 1. */
      readonly relativeHumidity?: number;
      /** Dew-point temperature, K. */
      readonly dewPoint?: number;
      /** Mole fraction of carbon dioxide; default 0.0004. */
      readonly carbonDioxideFraction?: number;
    }
  | {
      readonly kind: "siteFromDensityAltitude";
      /** Site altitude above mean sea level, m. */
      readonly altitude: number;
      /** Density altitude, m. */
      readonly densityAltitude: number;
      /** Air temperature, K. */
      readonly temperature: number;
    }
  | {
      readonly kind: "armyStandardMetro";
      /** Site altitude above mean sea level, m. */
      readonly altitude?: number;
      /** Site air temperature, K. */
      readonly temperature?: number;
      /** Site station pressure, Pa. */
      readonly pressure?: number;
    }
  | {
      readonly kind: "uniform";
      /** Density, kg/m³. */
      readonly density: number;
      /** Speed of sound, m/s. */
      readonly speedOfSound: number;
      /** Temperature, K. */
      readonly temperature: number;
    };

/**
 * A wind that is the same everywhere.
 *
 * - `constant`: components in m/s; omitted components are zero.
 *   `downrange` is positive for a tailwind, `vertical` upward and
 *   `crossrange` to the right looking downrange.
 * - `compass`: a horizontal wind of `speed` (m/s) blowing from
 *   `fromDirection` for a shot toward `shotAzimuth` (radians clockwise from
 *   north).
 * - `clock`: a horizontal wind of `speed` (m/s) blowing from a clock
 *   position: 12 is from the target (a headwind), 3 from the right, 6 from
 *   behind, 9 from the left. Fractional hours are allowed.
 */
export type UniformWind =
  | {
      readonly kind: "constant";
      readonly downrange?: number;
      readonly vertical?: number;
      readonly crossrange?: number;
    }
  | {
      readonly kind: "compass";
      readonly speed: number;
      readonly fromDirection: number;
      readonly shotAzimuth: number;
    }
  | { readonly kind: "clock"; readonly speed: number; readonly hours: number };

/**
 * A wind model: a {@link UniformWind}, or
 *
 * - `rangeSegmented`: `[start (m), wind]` segments of horizontal range from
 *   the muzzle, the first starting at 0, the others each at least 1e-9 m
 *   beyond the previous; each applies up to the next.
 * - `heightProfile`: `[height above the muzzle (m), wind]` points (at least
 *   two, strictly increasing), linear in height between them. A height
 *   outside the profile is an {@link OutOfRangeError}.
 */
export type Wind =
  | UniformWind
  | {
      readonly kind: "rangeSegmented";
      readonly segments: readonly (readonly [number, UniformWind])[];
    }
  | {
      readonly kind: "heightProfile";
      readonly points: readonly (readonly [number, UniformWind])[];
    };

/**
 * The integration method: classical fourth-order Runge–Kutta.
 *
 * - `adaptive` (the default): step-doubling error control. Omitted
 *   tolerances keep the library defaults (relative 1e-10, position 1e-9 m,
 *   velocity 1e-9 m/s, spin rate 1e-9 rad/s).
 * - `fixed`: a fixed time step in seconds, with no error control.
 */
export type Integrator =
  | {
      readonly kind: "adaptive";
      /** Relative tolerance (dimensionless). */
      readonly relativeTolerance?: number;
      /** Absolute tolerance for position components, m. */
      readonly positionTolerance?: number;
      /** Absolute tolerance for velocity components, m/s. */
      readonly velocityTolerance?: number;
      /** Absolute tolerance for the spin rate, rad/s. */
      readonly spinTolerance?: number;
      /**
       * Absolute tolerance for the axis vector components of the
       * six-degree-of-freedom model (dimensionless). Default 1e-10.
       */
      readonly axisTolerance?: number;
      /**
       * Absolute tolerance for the components of the angular momentum
       * divided by the transverse moment of inertia, H/I_y, of the
       * six-degree-of-freedom model, rad/s. Default 1e-9.
       */
      readonly angularMomentumTolerance?: number;
    }
  | {
      readonly kind: "fixed";
      /** Time step, s. */
      readonly step: number;
    };

/**
 * The formula for the yaw of repose of the modified point-mass model
 * (R. L. McCoy, *Modern Exterior Ballistics*, §9.7):
 *
 * - `lieskeReiter` (default): (9.56), with the Magnus force and moment,
 *   solved self-consistently with the equations of motion.
 * - `classical`: (9.57), without the Magnus force or moment.
 * - `bradley`: (9.61), the closed form with the Magnus force and without the
 *   Magnus moment.
 */
export type YawOfRepose = "lieskeReiter" | "classical" | "bradley";

/**
 * The trajectory model.
 *
 * - `pointMass` (default): drag and gravity on a point mass (McCoy Ch. 8); no
 *   spin drift.
 * - `modifiedPointMass`: adds the lift, Magnus force and yaw drag due to the
 *   yaw of repose (McCoy §9.7), so spin drift appears in `windage`. Needs
 *   `projectile.spin` with the tables listed under {@link SpinProperties}.
 *   It neglects the transient yawing motion, needs a gyroscopically
 *   stable projectile and assumes a small yaw of repose (see
 *   `yawOfReposeLimit`).
 * - `sixDegreesOfFreedom`: the rigid-body model of McCoy §9.1–9.3 (research
 *   mode): the axis direction and angular momentum are integrated with the
 *   position and velocity under the full force and moment system, so the
 *   yawing motion after launch, the yaw of repose, coning, spin drift and
 *   aerodynamic jump all follow from the motion. Needs `projectile.spin`
 *   with the tables listed under {@link SpinProperties}, a single
 *   ballistic coefficient (no bands) and `aerodynamicJump` off. Much
 *   slower than the other models.
 */
export type Model =
  | { readonly kind: "pointMass" }
  | {
      readonly kind: "modifiedPointMass";
      /** Default `"lieskeReiter"`. */
      readonly yawOfRepose?: YawOfRepose;
    }
  | {
      readonly kind: "sixDegreesOfFreedom";
      /**
       * Initial pitch of the axis above the bore, rad (vertical sense of
       * the earth frame), strictly between −π/2 and π/2. Default 0.
       */
      readonly pitch?: number;
      /**
       * Initial yaw of the axis to the right of the bore, rad (horizontal
       * sense of the earth frame), strictly between −π/2 and π/2. Default 0.
       */
      readonly yaw?: number;
      /**
       * Initial angular velocity about the upward axis perpendicular to the
       * projectile's axis, rad/s; positive turns the nose to the left
       * (McCoy's ω_y0). Default 0.
       */
      readonly angularVelocityAboutY?: number;
      /**
       * Initial angular velocity about the horizontal rightward axis, rad/s;
       * positive turns the nose up (McCoy's ω_z0). Default 0.
       */
      readonly angularVelocityAboutZ?: number;
    };

/**
 * A shot: a projectile fired at a muzzle velocity into an atmosphere, with
 * a sight and bore geometry. Omitted fields take the defaults shown.
 */
export interface Shot {
  readonly projectile: Projectile;
  readonly atmosphere: Atmosphere;
  /** Muzzle velocity, m/s. */
  readonly muzzleVelocity: number;
  /**
   * Bore elevation relative to the line of sight in the rifle's frame,
   * rad, strictly between −π/2 and π/2. Default 0.
   */
  readonly elevation?: number;
  /** Bore windage angle relative to the line of sight, rad (positive right). Default 0. */
  readonly windage?: number;
  /** Height of the sight above the bore axis at the muzzle, m. Default 0. */
  readonly sightHeight?: number;
  /** Lateral offset of the sight from the bore, m (positive right). Default 0. */
  readonly lateralSightOffset?: number;
  /** Angle of the line of sight above the horizontal, rad (positive uphill). Default 0. */
  readonly lineOfSightAngle?: number;
  /** Rotation of the rifle about the line of sight, rad (positive: top to the right). Default 0. */
  readonly cant?: number;
  /**
   * Altitude of the muzzle above mean sea level, m. Default 0. The
   * atmosphere is evaluated at this altitude plus the height above the
   * muzzle's horizontal plane, or with `normalGravity` plus the change in
   * height above the ellipsoid, which includes the earth's curvature.
   */
  readonly muzzleAltitude?: number;
  /**
   * Magnitude of gravity, m/s², constant along the path. Default 9.80665.
   * It should be the local effective gravity (including the centrifugal
   * acceleration of the earth's rotation). Not together with
   * `normalGravity`.
   */
  readonly gravity?: number;
  /**
   * WGS 84 normal gravity evaluated at the projectile's position at every
   * step, instead of a constant magnitude. Not together with `gravity`.
   * Default: off (constant gravity).
   */
  readonly normalGravity?: NormalGravity;
  /** The wind. Default: no wind. */
  readonly wind?: Wind;
  /** The integration method. Default: adaptive. */
  readonly integrator?: Integrator;
  /** Maximum number of integration steps. Default 10,000,000. */
  readonly maxSteps?: number;
  /**
   * The rotation of the earth: adds the Coriolis acceleration −2 Ω × V with
   * the full rotation vector (McCoy (8.27)). Default: off.
   */
  readonly earthRotation?: EarthRotation;
  /**
   * Turns the launch direction by the aerodynamic jump due to the wind at
   * the muzzle (see {@link aerodynamicJump}). Needs `projectile.spin` with
   * `liftForce` and `overturningMoment`. Default false.
   */
  readonly aerodynamicJump?: boolean;
  /** The trajectory model. Default `{ kind: "pointMass" }`. */
  readonly model?: Model;
  /**
   * The largest yaw of repose the modified point-mass model accepts, rad,
   * strictly between 0 and π/2. Default 5° (0.0873 rad): the model takes
   * cos α_t as 1 and the lift and Magnus force as linear in the yaw. A larger
   * yaw of repose is an {@link OutOfRangeError} of kind `YawOfReposeTooLarge`.
   */
  readonly yawOfReposeLimit?: number;
}

/**
 * The firing point's latitude and the azimuth of the line of sight, for the rotation of
 * the earth. The earth's angular velocity is ω = 7.292115e-5 rad/s
 * (WGS 84).
 */
export interface EarthRotation {
  /** Latitude, rad (positive north, −π/2 to π/2). */
  readonly latitude: number;
  /**
   * Azimuth of the line of sight (its horizontal projection), rad
   * clockwise from true north.
   */
  readonly azimuth: number;
}

/**
 * WGS 84 normal gravity along the trajectory (NIMA TR8350.2, 3rd ed. with
 * Amendment 1, (4-5)–(4-15)): the gravity of the rotating level
 * ellipsoid, including the centrifugal acceleration of the earth's
 * rotation. Its magnitude is evaluated at the projectile's true position
 * (from the muzzle's latitude and height and the azimuth of fire); its
 * direction stays along the vertical at the muzzle (the turning of the
 * vertical with the earth's curvature, about 1.6e-4 rad per km of
 * horizontal distance, and the inclination of normal gravity to the
 * geodetic normal above the ellipsoid, about 8e-7 rad per km of height at
 * mid-latitudes, are not modelled). The atmosphere is then evaluated at
 * the projectile's true height: `muzzleAltitude` plus its change in height
 * above the ellipsoid from the muzzle, which includes the earth's
 * curvature. The geoid is taken parallel to the ellipsoid over the path,
 * so that altitude is off by the change in geoid undulation between the
 * muzzle and the projectile, which is not modelled (it can be bounded from
 * a geoid model for the site). The wind is still evaluated at the height
 * above the muzzle's horizontal plane. Every point of the
 * path must lie between −1 km and 100 km above the ellipsoid, or the
 * trajectory throws an {@link OutOfRangeError} of kind
 * `GravityHeightOutOfRange`.
 */
export interface NormalGravity {
  /** Geodetic latitude of the muzzle, rad (positive north, −π/2 to π/2). */
  readonly latitude: number;
  /**
   * Height of the muzzle above the WGS 84 ellipsoid, m (−1000 to 100000).
   * This is the height a GNSS receiver reports, not the altitude above
   * mean sea level used by the atmosphere (`muzzleAltitude`); the two
   * differ by the geoid undulation, up to about ±100 m.
   */
  readonly ellipsoidalHeight: number;
  /**
   * Azimuth of fire (the line of sight's horizontal projection), rad
   * clockwise from true north. The same convention as
   * {@link EarthRotation}.
   */
  readonly azimuth: number;
}

/** One row of a trajectory table. */
export interface TrajectoryPoint {
  /** Distance along the line of sight, m. */
  readonly range: number;
  /** Horizontal distance from the muzzle along the azimuth of fire, m. */
  readonly horizontalRange: number;
  /** Time of flight, s. */
  readonly time: number;
  /** Height above the muzzle, m. */
  readonly height: number;
  /** Height above the line of sight, normal to it, m (positive up). */
  readonly heightAboveLineOfSight: number;
  /** Horizontal deflection from the line of sight, m (positive right). */
  readonly windage: number;
  /** Speed relative to the ground, m/s. */
  readonly velocity: number;
  /** Speed relative to the air, m/s. */
  readonly airspeed: number;
  /** Mach number. */
  readonly mach: number;
  /** Kinetic energy, J; present only when the projectile mass is known. */
  readonly energy?: number;
  /** Spin rate, rad/s; present when `projectile.spin` has `spinDamping`. */
  readonly spinRate?: number;
  /**
   * Gyroscopic stability factor S_g = P²/(4M) (McCoy (10.85)); negative for
   * a statically stable projectile (C_Mα < 0). Present when the spin rate
   * is integrated and `overturningMoment` covers this Mach number with a
   * nonzero value (not in a vacuum).
   */
  readonly gyroscopicStability?: number;
  /**
   * Dynamic stability factor S_d = 2T/H (McCoy (10.107)); present when
   * `liftForce`, `pitchDamping` and `magnusMoment` cover this Mach number
   * and H is nonzero (not in a vacuum).
   */
  readonly dynamicStability?: number;
  /**
   * Yaw of repose: the total angle of attack α_t between the axis and the
   * velocity relative to the air, rad. Present with the modified point-mass
   * model (not in a vacuum).
   */
  readonly yawOfRepose?: number;
  /**
   * Vertical component of the yaw of repose (nose above the air-relative
   * velocity positive), rad: the angle whose sine is the component of the
   * yaw vector along the upward normal to the air-relative velocity. Absent
   * when that velocity is vertical.
   */
  readonly yawOfReposeVertical?: number;
  /**
   * Horizontal component of the yaw of repose (nose to the right positive),
   * rad, defined like `yawOfReposeVertical`.
   */
  readonly yawOfReposeHorizontal?: number;
  /**
   * Total angle of attack α_t between the axis and the velocity relative to
   * the air, rad. Present with the six-degree-of-freedom model.
   */
  readonly angleOfAttack?: number;
  /**
   * Vertical component of the angle of attack (McCoy's pitch α, nose up
   * positive), rad, defined like `yawOfReposeVertical`.
   */
  readonly angleOfAttackVertical?: number;
  /**
   * Horizontal component of the angle of attack (McCoy's yaw β, nose right
   * positive), rad, defined like `yawOfReposeVertical`.
   */
  readonly angleOfAttackHorizontal?: number;
  /**
   * Unit vector along the projectile's axis (tail to nose), components
   * (downrange, up, right). Present with the six-degree-of-freedom model.
   */
  readonly axis?: readonly [number, number, number];
  /**
   * Angular velocity of the projectile relative to the earth frame,
   * components (downrange, up, right), rad/s. Present with the
   * six-degree-of-freedom model.
   */
  readonly angularVelocity?: readonly [number, number, number];
  /**
   * Largest departure |x·x − 1| of the integrated axis vector from unit
   * length up to this point (an integration accuracy check). Present with
   * the six-degree-of-freedom model.
   */
  readonly axisLengthError?: number;
  /**
   * The coefficients whose table is borrowed and those whose table is
   * estimated. Experimental.
   */
  readonly coefficientOrigins: CoefficientOrigins;
}

/** The desired point of impact relative to the line of sight, m. */
export interface ZeroOffset {
  /** Height above the line of sight, m. Default 0. */
  readonly height?: number;
  /** Horizontal offset to the right, m. Default 0. */
  readonly windage?: number;
}

/** The bore angles found by {@link zero}, relative to the line of sight. */
export interface ZeroSolution {
  /** Bore elevation, rad. */
  readonly elevation: number;
  /** Bore windage angle, rad. */
  readonly windage: number;
}

/** The lead on a moving target found by {@link lead}. */
export interface Lead {
  /** Windage angle of the bore that hits the moving target, rad. */
  readonly windage: number;
  /** Lead angle (relative to the windage that hits the target at rest), rad. */
  readonly angle: number;
  /** Linear lead: the target's motion during the time of flight, m. */
  readonly distance: number;
  /** Time of flight to the target distance, s. */
  readonly timeOfFlight: number;
}

/** The state of the air at one altitude. */
export interface Air {
  /** Density, kg/m³. */
  readonly density: number;
  /** Speed of sound, m/s. */
  readonly speedOfSound: number;
  /** Temperature, K. */
  readonly temperature: number;
}

/**
 * A user-supplied relation between propellant temperature and muzzle
 * velocity (an empirical relation; interior ballistics is not modelled).
 *
 * - `linear`: V(T) = referenceVelocity + sensitivity × (T −
 *   referenceTemperature), with velocities in m/s, temperatures in K and
 *   the sensitivity in (m/s)/K.
 * - `table`: `[temperature (K), velocity (m/s)]` points, interpolated
 *   linearly and never extrapolated.
 */
export type MuzzleVelocityRelation =
  | {
      readonly kind: "linear";
      readonly referenceVelocity: number;
      readonly referenceTemperature: number;
      readonly sensitivity: number;
    }
  | { readonly kind: "table"; readonly points: readonly Pair[] };

/** Aerodynamic coefficients at one Mach number (dimensionless). */
export interface AerodynamicCoefficients {
  /** Drag force coefficient C_D. */
  readonly drag: number;
  /** Lift force coefficient C_Lα. */
  readonly liftForce: number;
  /** Overturning moment coefficient C_Mα (positive when destabilizing). */
  readonly overturningMoment: number;
  /** Pitch damping moment coefficient sum C_Mq + C_Mα̇. */
  readonly pitchDamping: number;
  /** Magnus moment coefficient C_Mpα. */
  readonly magnusMoment: number;
  /** Magnus force coefficient C_Npα (does not enter the linear theory). Default 0. */
  readonly magnusForce?: number;
}

/** The dimensionless inputs of the linear stability theory. */
export interface StabilityParameters {
  /** ρ S d / (2m) with S = π d²/4. */
  readonly densityFactor: number;
  /** m d² / I_x. */
  readonly axialInertiaFactor: number;
  /** m d² / I_y. */
  readonly transverseInertiaFactor: number;
  /** Spin ratio p d / V, rad per caliber (positive for right-hand spin). */
  readonly spinRatio: number;
  /** The coefficients. */
  readonly coefficients: AerodynamicCoefficients;
}

/** One epicyclic mode of the yawing motion, ξ ∝ e^{(λ + iφ′)s}. */
export interface EpicyclicMode {
  /** Turning rate φ′, rad per caliber of path. */
  readonly frequency: number;
  /** Damping exponent λ, per caliber (negative when the mode decays). */
  readonly damping: number;
}

/** The linearized pitching and yawing motion at one state (McCoy Ch. 10). */
export interface LinearStability {
  /** P = (I_x/I_y)(p d/V). */
  readonly spinTerm: number;
  /** M = k_y⁻² C*_Mα. */
  readonly overturningTerm: number;
  /** H = C*_Lα − C*_D − k_y⁻² (C*_Mq + C*_Mα̇). */
  readonly dampingTerm: number;
  /** T = C*_Lα + k_x⁻² C*_Mpα. */
  readonly magnusLiftTerm: number;
  /** Gyroscopic stability factor S_g = P²/(4M). */
  readonly gyroscopicStability: number;
  /** Dynamic stability factor S_d = 2T/H. */
  readonly dynamicStability: number;
  /** The fast mode: exact root of the characteristic equation. */
  readonly fastMode: EpicyclicMode;
  /** The slow mode: exact root of the characteristic equation. */
  readonly slowMode: EpicyclicMode;
  /** The book's first-order fast mode (10.102)/(10.104); absent if P² ≤ 4M. */
  readonly approximateFastMode?: EpicyclicMode;
  /** The book's first-order slow mode (10.103)/(10.105); absent if P² ≤ 4M. */
  readonly approximateSlowMode?: EpicyclicMode;
  /** McCoy's criterion: H > 0 and 4M < P² S_d (2 − S_d). */
  readonly dynamicallyStable: boolean;
}

/** The conditions at the muzzle that determine the aerodynamic jump. */
export interface MuzzleConditions {
  /** Muzzle velocity, m/s. */
  readonly muzzleVelocity: number;
  /** Mach number at the muzzle. */
  readonly mach: number;
  /** Air density, kg/m³. */
  readonly density: number;
  /** Wind across the bore toward the rifle's right, m/s. Default 0. */
  readonly crosswind?: number;
  /** Wind across the bore toward the rifle's top, m/s. Default 0. */
  readonly verticalWind?: number;
}

/** The aerodynamic jump: deflection of the line of departure, rad. */
export interface AerodynamicJump {
  /** Toward the rifle's top, rad (positive up). */
  readonly vertical: number;
  /** Toward the rifle's right, rad (positive right). */
  readonly horizontal: number;
}

/**
 * The inputs of Miller's empirical stability rule
 * ({@link millerStabilityFactor}, {@link millerTwistFor}). **Experimental.**
 */
export interface MillerStability {
  /** Bullet mass, kg. Finite and positive. */
  readonly mass: number;
  /** Bullet diameter, m. Finite and positive. */
  readonly diameter: number;
  /** Total bullet length, tip included, m. Finite and positive. */
  readonly length: number;
  /**
   * The rifling twist. Its direction does not enter the stability factor;
   * {@link millerTwistFor} returns a twist of the same direction.
   */
  readonly twist: Twist;
  /**
   * Length of the metal part of a plastic-tipped bullet, m: positive and
   * at most `length`. When given, the form for plastic-tipped bullets is
   * used. Equal to `length` it gives the original rule exactly.
   */
  readonly metalLength?: number;
  /**
   * Muzzle velocity, m/s. Default {@link MILLER_REFERENCE_MUZZLE_VELOCITY}
   * (2800 ft/s). Below 1120 ft/s the correction for 1120 ft/s is used.
   */
  readonly muzzleVelocity?: number;
  /**
   * Air density at the muzzle, kg/m³. Default
   * {@link MILLER_REFERENCE_AIR_DENSITY} (0.075126 lb/ft³).
   */
  readonly airDensity?: number;
}

/**
 * A gyroscopic stability factor at the muzzle estimated by
 * {@link millerStabilityFactor}. **Experimental.** An empirical estimate,
 * given also outside the cases the rule was tested on, with flags.
 */
export interface MillerEstimate {
  /** The estimated gyroscopic stability factor at the muzzle. */
  readonly value: number;
  /**
   * Whether the bullet's length is outside the lengths of the cases the
   * rule was tested on, 3.14 to 5.48 calibres. The ends are inside, to
   * within the rounding of the quotient of length and diameter (1e-12
   * relative).
   */
  readonly lengthOutsideTestedRange: boolean;
  /**
   * Whether the muzzle velocity is outside the velocities of the cases
   * the rule was tested on, 1120 to 3696 ft/s. The ends are inside, to
   * within rounding (1e-12 relative).
   */
  readonly velocityOutsideTestedRange: boolean;
  /** Whether the form for plastic-tipped bullets was used. */
  readonly plasticTipForm: boolean;
}

/**
 * A rifling twist estimated by {@link millerTwistFor}. **Experimental.**
 * An empirical estimate, with the same flags as {@link MillerEstimate}.
 */
export interface MillerTwistEstimate {
  /** The estimated twist, in the direction of the twist given. */
  readonly twist: Twist;
  /**
   * Whether the bullet's length is outside the lengths of the cases the
   * rule was tested on, 3.14 to 5.48 calibres. The ends are inside, to
   * within the rounding of the quotient of length and diameter (1e-12
   * relative).
   */
  readonly lengthOutsideTestedRange: boolean;
  /**
   * Whether the muzzle velocity is outside the velocities of the cases
   * the rule was tested on, 1120 to 3696 ft/s. The ends are inside, to
   * within rounding (1e-12 relative).
   */
  readonly velocityOutsideTestedRange: boolean;
  /** Whether the form for plastic-tipped bullets was used. */
  readonly plasticTipForm: boolean;
}

/**
 * A measurement at a distance along the line of sight, with its standard
 * uncertainty in the same unit: `height` above the line of sight (m),
 * `windage` (m), `velocity` relative to the ground (m/s) or `timeOfFlight`
 * (s).
 */
export interface Observation {
  /** Distance along the line of sight, m. */
  readonly distance: number;
  /** What was measured. */
  readonly kind: "height" | "windage" | "velocity" | "timeOfFlight";
  /** The measured value. */
  readonly value: number;
  /** Its standard uncertainty (finite, positive). */
  readonly uncertainty: number;
}

/** A shot and the observations made with it. */
export interface TruingConfiguration {
  /** The shot, with its nominal muzzle velocity and ballistic coefficient. */
  readonly shot: Shot;
  /** The observations. */
  readonly observations: readonly Observation[];
}

/**
 * The settings of a fit. Select at least one parameter.
 *
 * - `muzzleVelocity`: fit the muzzle velocity of the first configuration;
 *   the others move by the same amount.
 * - `ballisticCoefficientScale`: fit a factor applied to every
 *   configuration's ballistic coefficient.
 * - `dragCorrectionKnots`: fit corrections δ at these Mach numbers (at
 *   least two, increasing, spanning the Mach numbers flown); the drag
 *   coefficient is multiplied by 1 + δ, linear between knots.
 * - `observationUncertainty`: `known` (default) takes the uncertainties as
 *   true; `relativeOnly` scales them by √(χ²/(n − p)) and uses Student-t
 *   intervals.
 * - `confidenceLevel`: of the intervals, default 0.95.
 * - `integrator`: for every trajectory of the fit; default adaptive with
 *   relative tolerance 1e-12.
 * - `maxIterations`: default 100.
 * - `liftMomentCorrection`: fit one correction of the ratio of the lift
 *   force to the overturning moment coefficient of a spinning projectile
 *   to observed windages, carried by the named table
 *   ({@link LiftMomentCorrection}). Experimental.
 * - `windageOffset`: fit one windage zero offset (rad), shared by all
 *   configurations and added to the windage angle of every shot. Its
 *   effect is proportional to the distance, so only windages over a span
 *   of distances tell it from the spin drift: windages at one distance
 *   are refused, and a short span leaves a wide interval.
 * - `crosswindUncertainties`: the standard uncertainty (m/s, finite and
 *   positive) of the mean crosswind of each configuration, in the order of
 *   the configurations; `null` for a configuration whose wind is taken as
 *   exact. A uniform crosswind is then fitted for the configuration, added
 *   to the wind of its shot, with the observation "0 ± the uncertainty".
 *   A crosswind is never fitted freely.
 * - `earthRotationRequired`: default `true`. A fit of a correction then
 *   throws unless every shot has `earthRotation`: the horizontal Coriolis
 *   deflection is a large part of the spin drift and would go into the
 *   correction. `false` is the statement that the observations do not
 *   contain the deflection (synthetic data computed without it).
 */
export interface TruingSettings {
  readonly muzzleVelocity?: boolean;
  readonly ballisticCoefficientScale?: boolean;
  readonly dragCorrectionKnots?: readonly number[];
  readonly observationUncertainty?: "known" | "relativeOnly";
  readonly confidenceLevel?: number;
  readonly integrator?: Integrator;
  readonly maxIterations?: number;
  readonly liftMomentCorrection?: LiftMomentCorrection;
  readonly windageOffset?: boolean;
  readonly crosswindUncertainties?: readonly (number | null)[];
  readonly earthRotationRequired?: boolean;
}

/**
 * The table that carries a fitted correction of the ratio of the lift
 * force coefficient C_Lα to the overturning moment coefficient C_Mα.
 * Experimental.
 *
 * The spin drift of the modified point-mass model is, to first order,
 * proportional to (I_x p / (m d)) · C_Lα / C_Mα along the flight. Observed
 * windages therefore determine **one factor on that combination and
 * nothing finer**: they cannot tell an error of C_Lα from an error of
 * C_Mα, of the position of the centre of gravity, of the axial moment of
 * inertia, of the twist rate or of the spin damping. The three kinds are
 * three ways to carry that one factor and fit the same observations
 * equally well as long as the corrected projectile stays gyroscopically
 * stable: the two kinds on the overturning moment cannot carry a drift
 * below the fraction 1/S_g of the model's (S_g the gyroscopic stability
 * factor) and are refused there with a reason that says so, while
 * the lift force coefficient does not enter the stability factor.
 * `liftForceScale` can make the
 * drift smaller without limit and larger by some tens of times at most,
 * and the windage is proportional to the factor only while the factor
 * times h_L (of the order of 0.01 for a rifle bullet) is small. The choice is your
 * statement of which table is believed
 * to be in error, not something the fit finds, and it decides what the
 * corrected projectile predicts wherever one of the two tables is read
 * alone (the gyroscopic stability factor, for example). Only one can be
 * selected, because no observation of this kind separates two of them.
 *
 * - `liftForceScale`: the lift force table is multiplied by a fitted
 *   positive factor (start 1).
 * - `overturningMomentScale`: the overturning moment table is multiplied
 *   by a fitted factor (start 1). The windage changes nearly as 1 over the
 *   factor, so its linearised interval is only indicative when wide.
 *   The yaw term of the overturning moment, a table of its own, is not
 *   scaled.
 * - `centerOfGravityShift`: the overturning moment becomes
 *   C_Mα + Δ C_Nα with a fitted shift Δ of the centre of gravity, in
 *   calibres toward the tail (start 0), as
 *   {@link transferMomentCoefficient} does it, with `normalForce` the
 *   normal force coefficient table ({@link normalForceTable}). Only the
 *   zero-yaw overturning moment is changed, and the shift must leave
 *   every value of the table its sign.
 *
 * The reported standard error is conditional on that choice and on the
 * twist, the moments of inertia, the spin damping, the Magnus
 * coefficients, the cant and everything else that is not fitted being
 * exact: their errors go into the fitted value. The correction applies to
 * the whole table, though the observations probe only the Mach numbers
 * flown; nothing is extended beyond the Mach range of the tables.
 */
export type LiftMomentCorrection =
  | { readonly kind: "liftForceScale" }
  | { readonly kind: "overturningMomentScale" }
  | { readonly kind: "centerOfGravityShift"; readonly normalForce: CoefficientTable };

/**
 * A fitted parameter. The estimate of `centerOfGravityShift` is in
 * calibres, of `windageOffset` in rad, and of `crosswind` (the uniform
 * crosswind added to the wind of the configuration with that index) in
 * m/s.
 */
export type FittedParameter =
  | { readonly kind: "muzzleVelocity" }
  | { readonly kind: "ballisticCoefficientScale" }
  | { readonly kind: "dragCorrection"; readonly mach: number }
  | { readonly kind: "liftForceScale" }
  | { readonly kind: "overturningMomentScale" }
  | { readonly kind: "centerOfGravityShift" }
  | { readonly kind: "windageOffset" }
  | { readonly kind: "crosswind"; readonly configuration: number }
  | { readonly kind: "other" };

/** An estimate with its standard error and two-sided confidence interval. */
export interface Estimate {
  readonly value: number;
  readonly standardError: number;
  readonly lower: number;
  readonly upper: number;
}

/** The result of {@link fitTruing}. */
export interface TruingResult {
  /** The fitted parameters, in the order of `estimates`. */
  readonly parameters: readonly FittedParameter[];
  /**
   * Estimates in the order of `parameters`: m/s for the muzzle velocity
   * and a crosswind, rad for the windage zero offset, calibres for a shift
   * of the centre of gravity, dimensionless for the scale factors and drag
   * corrections.
   */
  readonly estimates: readonly Estimate[];
  /**
   * Correlation matrix ρ of the parameters (dimensionless); the covariance
   * of parameters i and j is ρ_ij × standardError_i × standardError_j.
   */
  readonly correlation: readonly (readonly number[])[];
  /** χ² at the solution. */
  readonly chiSquared: number;
  /** n − p. */
  readonly degreesOfFreedom: number;
  /** Factor applied to the observation uncertainties (1 when known). */
  readonly uncertaintyScale: number;
  /** Confidence level of the intervals. */
  readonly confidenceLevel: number;
  /** Condition number of the column-scaled Jacobian at the solution. */
  readonly conditionNumber: number;
  /** Normalized residuals (y − f)/σ, by configuration. */
  readonly residuals: readonly (readonly number[])[];
  /** Iterations taken. */
  readonly iterations: number;
  /**
   * Normalized residuals (0 − w)/σ_w of the fitted crosswinds, in the
   * order of the crosswind parameters; empty without any. They are part
   * of `chiSquared` and of the count of observations.
   */
  readonly priorResiduals: readonly number[];
  /**
   * The correction of the lift-to-moment ratio that was fitted; absent
   * without one.
   */
  readonly liftMomentCorrection?: LiftMomentCorrection;
}

/**
 * The precision that a set of configurations can give
 * ({@link expectedTruingPrecision}): the standard errors and correlations
 * of the parameters if the observations equalled the predictions of the
 * shots as given. Experimental.
 */
export interface ExpectedPrecision {
  /** The parameters, in the order of `standardErrors`. */
  readonly parameters: readonly FittedParameter[];
  /**
   * Standard errors in the units of the estimates of a fit, with the
   * observation uncertainties as given. That of a scale factor, whose
   * starting value is 1, is also its relative standard error.
   */
  readonly standardErrors: readonly number[];
  /** Correlation matrix of the parameters (dimensionless). */
  readonly correlation: readonly (readonly number[])[];
  /** Condition number of the column-scaled Jacobian at the starting point. */
  readonly conditionNumber: number;
}

/** A speed measured at a distance along the line of sight. */
export interface VelocityAt {
  /** Distance along the line of sight, m. */
  readonly distance: number;
  /** Speed relative to the ground, m/s. */
  readonly velocity: number;
}

/** A normal or uniform distribution, in the input's SI unit. */
export type Distribution =
  | { readonly kind: "normal"; readonly mean: number; readonly standardDeviation: number }
  | { readonly kind: "uniform"; readonly low: number; readonly high: number };

/**
 * The uncertain inputs. For `muzzleVelocity` (m/s),
 * `ballisticCoefficientScale`, `temperature` (K), `pressure` (Pa),
 * `relativeHumidity` (0 to 1) and `range` (target distance, m) the
 * distribution is of the value itself. For `windDownrange`,
 * `windVertical`, `windCrossrange` (m/s, a uniform wind added to the
 * shot's) and `elevation`, `windage`, `cant` (rad, added to the shot's
 * angles) it is of an added amount. The atmospheric inputs need
 * `siteConditions`.
 */
export interface UncertainInputs {
  readonly muzzleVelocity?: Distribution;
  readonly ballisticCoefficientScale?: Distribution;
  readonly windDownrange?: Distribution;
  readonly windVertical?: Distribution;
  readonly windCrossrange?: Distribution;
  readonly temperature?: Distribution;
  readonly pressure?: Distribution;
  readonly relativeHumidity?: Distribution;
  readonly elevation?: Distribution;
  readonly windage?: Distribution;
  readonly cant?: Distribution;
  readonly range?: Distribution;
}

/** A target in the plane normal to the line of sight. */
export interface Target {
  /** Distance along the line of sight, m. */
  readonly distance: number;
  /** A circle of `radius` or a rectangle `width` × `height`, m. */
  readonly shape:
    | { readonly kind: "circle"; readonly radius: number }
    | { readonly kind: "rectangle"; readonly width: number; readonly height: number };
  /** Height of the centre above the line of sight, m. Default 0. */
  readonly centerHeight?: number;
  /** Windage of the centre, m. Default 0. */
  readonly centerWindage?: number;
}

/**
 * Site conditions modified by the atmospheric inputs: altitude (m),
 * station pressure (Pa), temperature (K) and exactly one of
 * `relativeHumidity` (0 to 1) or `dewPoint` (K).
 */
export interface SiteConditions {
  readonly altitude: number;
  readonly pressure: number;
  readonly temperature: number;
  readonly relativeHumidity?: number;
  readonly dewPoint?: number;
  readonly carbonDioxideFraction?: number;
}

/**
 * An aerodynamic coefficient table of a spin description whose
 * uncertainty an analysis can take: the tables of {@link SpinProperties}
 * by the same names. `"magnusMoment"` addresses `magnusMoment` and
 * `yawDependentMagnusMoment` together, with the same random deviates.
 */
export type CoefficientName =
  | "spinDamping"
  | "overturningMoment"
  | "liftForce"
  | "pitchDamping"
  | "magnusMoment"
  | "magnusForce"
  | "yawDrag"
  | "overturningMomentYawTerm"
  | "pitchDampingForce";

/**
 * The distribution of the random deviate u of a coefficient term:
 * standard normal (the profile is then a standard deviation), or uniform
 * on [low, high] (finite, low < high, and high − low finite too; the
 * profile is then the size of one unit of the deviate). With `{ kind: "uniform", low: 0, high: 1 }` and a bound as
 * the profile, the coefficient lies between its tabulated value and that
 * value changed by the bound, every value in between equally likely: that
 * it is uniform is the caller's assumption, and the centre of the
 * analysis is then not the tabulated coefficient.
 */
export type CoefficientDeviate =
  | { readonly kind: "normal" }
  | { readonly kind: "uniform"; readonly low: number; readonly high: number };

/**
 * The uncertainty of one coefficient table in one term. Experimental.
 *
 * The perturbation w(M) acts on the node values of the table, which keeps
 * its Mach numbers and its interpolation: a node C at Mach M becomes
 * C (1 + w(M)) for `"relative"` and C + w(M) for `"absolute"`.
 *
 * The factor 1 + w of a relative term is not restricted. A normal deviate
 * of this library is at most √(2 × 53 ln 2) = 8.5717 (about 8.57) in
 * magnitude (the Box–Muller transform of a uniform deviate of 53 bits),
 * so with a normal deviate and a relative profile of 1/8.5717 = 0.1167
 * (about 0.117) or more the factor can
 * reach zero or reverse the sign of the coefficient in a sample; both
 * figures depend on that generator of deviates and on nothing else. What
 * happens to such a sample is decided by the trajectory model alone,
 * like any other sample.
 *
 * In a table with the shape-preserving cubic interpolation, the slope of
 * the curve at a node follows rules that switch (at a node equal to a
 * neighbour, and at an end node where the slope of the parabola through
 * the three end nodes is zero or three times the end secant). A term
 * that moves nodes relative to one another across such a switch changes
 * the curve differently on the two sides: the impact then has no single
 * derivative with respect to that deviate (see the difference checks of
 * {@link Sensitivity}, which show it only if the switch lies at the
 * mean).
 */
export interface CoefficientUncertainty {
  /** A fraction of the coefficient (0.1 is ten percent), or coefficient units. */
  readonly scale: "relative" | "absolute";
  /**
   * The size of the uncertainty against Mach number. A number: the same
   * at every Mach number. Pairs: `[Mach, value]` knots in increasing Mach
   * number, linear in between and undefined outside them; a table with a
   * node outside the knots is refused, never extrapolated.
   */
  readonly profile: number | readonly (readonly [number, number])[];
  /**
   * The correlation across Mach number; required with knots, and `"full"`
   * for a number. `"full"`: one deviate for the whole curve, for a
   * systematic error (the table is too high or too low everywhere
   * together). `"independent"`: one deviate per knot, for the scatter of
   * separately measured values. Using the wrong one misstates the spread
   * of the result by a factor of about √n for n knots that matter to the
   * flight.
   */
  readonly acrossMach?: "full" | "independent";
  /** Default normal. */
  readonly deviate?: CoefficientDeviate;
}

/**
 * One independent source of coefficient uncertainty: one member, or
 * several members that share one random deviate (all `"full"`, with the
 * same deviate), for coefficients whose errors come from one source.
 * Experimental.
 */
export interface CoefficientTerm {
  readonly members: readonly {
    readonly coefficient: CoefficientName;
    readonly uncertainty: CoefficientUncertainty;
  }[];
}

/** An uncertainty analysis of a shot at a target. */
export interface UncertaintyAnalysis {
  readonly shot: Shot;
  readonly target: Target;
  readonly inputs?: UncertainInputs;
  /** Needed when temperature, pressure or humidity is uncertain. */
  readonly siteConditions?: SiteConditions;
  /** Confidence level of the hit-probability intervals, default 0.95. */
  readonly confidenceLevel?: number;
  /**
   * The uncertain coefficient tables of the shot's spin description, as
   * mutually independent terms. Their random deviates are drawn after the
   * inputs above, in the order of the terms (within an `"independent"`
   * term, its knots in increasing Mach number). The uncertainty of a
   * coefficient is the sum of the terms that name it. The spread that
   * results is that of the trajectory model's output under these
   * distributions; it contains no error of the model itself.
   * Experimental.
   */
  readonly coefficientUncertainties?: readonly CoefficientTerm[];
  /**
   * What a Monte Carlo run does with a sample whose trajectory fails
   * (for the same reasons as a shot computed directly). `"abort"` (the
   * default): the first one ends the run with its error. `"count"`: the
   * run completes and lists the failures; a failed sample counts as not a
   * hit, and the mean, covariance and percentiles are those of the
   * samples that succeeded; the impact with every input at its mean is
   * then computed first, and its failure ends the run with that error.
   * Under `"abort"` a Monte Carlo run computes the samples only: the
   * impact at the means is not evaluated, so a configuration that fails
   * there but for none of the samples drawn returns a result.
   * {@link nominalImpact}, {@link sensitivities} and {@link errorBudget}
   * always evaluate the impact at the means, under either setting.
   * Experimental.
   */
  readonly failedSamples?: "abort" | "count";
}

/** A point of impact in the target plane, m. */
export interface Impact {
  /** Height above the line of sight, m. */
  readonly height: number;
  /** Windage, m (positive right). */
  readonly windage: number;
}

/**
 * The hit probability of a Monte Carlo analysis. The intervals are those
 * of a binomial proportion with `hits` successes in `samples` trials:
 * they express the Monte Carlo sampling error of `estimate` only.
 */
export interface HitProbability {
  /** The number of samples whose trajectory succeeded and whose impact is inside the target. */
  readonly hits: number;
  /** The number of samples attempted, failed ones included. */
  readonly samples: number;
  /** hits / samples. */
  readonly estimate: number;
  /** Clopper–Pearson exact interval (the default interval). */
  readonly clopperPearson: Pair;
  /** Wilson score interval. */
  readonly wilson: Pair;
  readonly confidenceLevel: number;
  /**
   * The number of samples whose trajectory failed (zero unless
   * `failedSamples` is `"count"`). They are counted as not hits:
   * `estimate` then estimates the probability that a shot is computed
   * and hits, which is no greater than the probability of a hit. Within
   * the sample, hits/samples and (hits + failed)/samples are the
   * smallest and largest fraction of hits the failed samples leave
   * possible; they bracket the estimate that would have been obtained
   * had every trajectory been computable, and are not bounds of the
   * probability itself.
   */
  readonly failed: number;
}

/** Why the trajectory of a sample failed, by the kind of its error. */
export type SampleFailureKind =
  | "coefficientPerturbation"
  | "gyroscopicallyUnstable"
  | "yawOfRepose"
  | "outOfRange"
  | "integration"
  | "invalidInput"
  | "other";

/**
 * The result of {@link monteCarlo}. When samples failed (`failedSamples:
 * "count"`), the impacts, mean, covariance and percentiles describe the
 * samples whose trajectories succeeded: they are conditional on the
 * trajectory model accepting the sample.
 */
export interface MonteCarloResult {
  /** The impact of every sample whose trajectory succeeded, in sampling order. */
  readonly impacts: readonly Impact[];
  readonly mean: Impact;
  /** Sample covariance of (height, windage), m² (square metres), divisor n − 1 for n impacts. */
  readonly covariance: readonly [Pair, Pair];
  readonly hitProbability: HitProbability;
  /** The requested quantiles of height and of windage, each separately. */
  readonly percentiles: readonly { readonly quantile: number; readonly height: number; readonly windage: number }[];
  /** The number of samples attempted, failed ones included: the same number as `hitProbability.samples`. */
  readonly samples: number;
  /** The samples whose trajectory failed, by number (from 0), in sampling order. */
  readonly failures: readonly { readonly index: number; readonly kind: SampleFailureKind }[];
  /** The sample number of each impact when some samples failed; empty when none did (impact i is sample i). */
  readonly sampleIndices: readonly number[];
  /**
   * The successful samples in which a criterion of the linear theory of
   * yawing motion was formed and fails at the muzzle or at the target: a
   * gyroscopic stability factor from 0 to 1, or a failed dynamic
   * stability criterion. They stay in the statistics: a flag reports the
   * linear criterion, not a failed trajectory.
   *
   * The criteria are evaluated only with `coefficientUncertainties`,
   * from the zero-yaw coefficients of the sample's tables, at the muzzle
   * and at the target only: a sample that is unstable only between the
   * two is not flagged. A criterion that cannot be formed is `false`
   * here without having been evaluated; the two counts below make the
   * distinction. A bullet whose zero-yaw coefficients fail the dynamic
   * criterion is flagged in essentially every sample although it flies:
   * the .308 in, 168 grain match bullet of R. L. McCoy, Modern Exterior
   * Ballistics, has a gyroscopic stability factor of 1.70 where its
   * dynamic stability factor of 0.1147 asks for more than 4.6 (§10.11),
   * and its slow mode grows to a limit cycle that McCoy attributes to
   * the nonlinear Magnus moment (§9.5, Example 9.1).
   *
   * With the modified point-mass model `gyroscopicallyUnstable` is never
   * `true`: that model rejects such a sample, which is then a failure
   * and not a flag.
   */
  readonly stabilityFlags: readonly {
    readonly index: number;
    readonly gyroscopicallyUnstable: boolean;
    readonly dynamicallyUnstable: boolean;
  }[];
  /**
   * The number of successful samples whose gyroscopic stability factor
   * is from 0 to 1 at the muzzle or at the target; absent if the
   * criterion was not evaluated: no `coefficientUncertainties`, or some
   * successful sample has a point at which the factor could not be
   * formed and no point at which it fails (no spin rate because the spin
   * description has no spin damping table and the model is not the
   * six-degree-of-freedom one; no overturning moment table, or one that
   * does not cover the Mach number or is zero there). `0` says it was
   * formed at both points of every successful sample and never failed;
   * an absent count says nothing about stability.
   *
   * With the modified point-mass model the count is `0` by construction
   * (or absent), since that model rejects a factor of 1 or less and the
   * sample is a failure: only the point-mass and six-degree-of-freedom
   * models can give a positive count.
   */
  readonly gyroscopicallyUnstableSamples?: number;
  /**
   * The same for the dynamic stability criterion, which also needs the
   * lift force, pitch damping and Magnus moment tables: without any one
   * of them it is never formed, and this is absent.
   */
  readonly dynamicallyUnstableSamples?: number;
  /** failed/samples with its Clopper–Pearson interval at the confidence level. */
  readonly failureFraction: { readonly estimate: number; readonly clopperPearson: Pair };
  /**
   * The coefficients whose table is borrowed and those whose table is
   * estimated: the samples change the values of such a table, not where
   * it came from. Experimental.
   */
  readonly coefficientOrigins: CoefficientOrigins;
}

/**
 * The name of an uncertain input; `"coefficientTerm"` for a random deviate
 * of a term of `coefficientUncertainties`.
 */
export type InputName = keyof UncertainInputs | "coefficientTerm" | "other";

/** The sensitivity of the impact to one input. */
export interface Sensitivity {
  readonly input: InputName;
  /** The input's mean, in its SI unit (m/s, K, Pa, rad, m or dimensionless). */
  readonly mean: number;
  /** The input's standard deviation, in the same unit. */
  readonly standardDeviation: number;
  /** (∂height/∂input) × standard deviation: height change per σ, m. */
  readonly heightPerStandardDeviation: number;
  /** (∂windage/∂input) × standard deviation: windage change per σ, m. */
  readonly windagePerStandardDeviation: number;
  /** (∂h/∂x)(x/h) for inputs that are values; absent otherwise. */
  readonly heightElasticity?: number;
  /** (∂w/∂x)(x/w) for inputs that are values; absent otherwise. */
  readonly windageElasticity?: number;
  /**
   * An indication (not a bound) of the error of
   * `heightPerStandardDeviation`, m: σ |h₊ − 2h₀ + h₋| / (x₊ − x₋) from
   * the three impacts of the central difference. If it is not small
   * beside the value, the value is limited by integration noise (tighten
   * the integrator tolerances), the impact is strongly non-linear in
   * the input, or it has no derivative there: at a kink with one-sided
   * derivatives s₊ and s₋ the value is σ(s₊ + s₋)/2 and this check
   * σ|s₊ − s₋|/2. A coefficient table with the shape-preserving cubic
   * interpolation has such a kink wherever a rule for the slope at a
   * node switches: at an interior node equal to a neighbour (a zero
   * secant); at an end node equal to its neighbour, or where the slope
   * of the parabola through the three end nodes is zero at the end; and
   * at an end node whose two secants differ in sign, where that slope
   * equals three times the end secant. Any term that moves nodes
   * relative to one another can meet one. The check sees only the step
   * of the difference, ±10⁻³ σ: a kink farther from the mean than that,
   * even well within one σ, does not show in it.
   */
  readonly heightDifferenceCheck: number;
  /** The same for `windagePerStandardDeviation`, m. */
  readonly windageDifferenceCheck: number;
  /**
   * For `"coefficientTerm"`: the index of the term in
   * `coefficientUncertainties`. The input is then the term's random
   * deviate: `mean` and `standardDeviation` are those of the deviate (0
   * and 1 for a normal one).
   */
  readonly term?: number;
  /** For a deviate of one knot of an `"independent"` term: the index of the knot. */
  readonly knot?: number;
  /** The Mach number of that knot. */
  readonly mach?: number;
  /** For `"coefficientTerm"`: the coefficients of the term. */
  readonly coefficients?: readonly CoefficientName[];
}

/**
 * The linearised error budget, largest contribution first. A term of
 * `coefficientUncertainties` is one row (the sum over its deviates); the
 * coefficients of a shared term appear together and cannot be told apart.
 */
export interface ErrorBudget {
  readonly contributions: readonly {
    readonly input: InputName;
    /** For `"coefficientTerm"`: the index of the term. */
    readonly term?: number;
    /** For `"coefficientTerm"`: the coefficients of the term. */
    readonly coefficients?: readonly CoefficientName[];
    /** (∂h/∂x)² σ², m². */
    readonly heightVariance: number;
    /** (∂w/∂x)² σ², m². */
    readonly windageVariance: number;
    /** Sum of both, m². */
    readonly total: number;
    /** Fraction of the sum over all inputs. */
    readonly fraction: number;
  }[];
  /** Linearised variance of the height, m². */
  readonly heightVariance: number;
  /** Linearised variance of the windage, m². */
  readonly windageVariance: number;
  /**
   * The coefficients whose table is borrowed and those whose table is
   * estimated. Experimental.
   */
  readonly coefficientOrigins: CoefficientOrigins;
}

/**
 * The boundary-layer assumption of the drag estimator (R. L. McCoy,
 * ARBRL-TR-02293, p. 20): `"laminarTurbulent"` (laminar on the nose,
 * turbulent behind it; advised for smooth projectiles under 20 mm) or
 * `"turbulentTurbulent"` (turbulent everywhere; advised for larger shell).
 */
export type BoundaryLayer = "laminarTurbulent" | "turbulentTurbulent";

/**
 * Projectile geometry for {@link estimateDrag}. The reference diameter is
 * in metres; every other length is in calibres (multiples of the reference
 * diameter). Omitted optional fields mean no boattail, no meplat and no
 * rotating band.
 */
export interface ProjectileGeometry {
  /** Reference diameter, m: 0.004 to 0.4 (4 to 400 mm, the method's range). */
  readonly referenceDiameter: number;
  /** Total length L_T, calibres: at least the nose length. */
  readonly totalLength: number;
  /** Nose length L_N, calibres: positive. */
  readonly noseLength: number;
  /**
   * Headshape parameter R_T/R, 0 (cone) to 1 (tangent ogive): the radius
   * of the tangent ogive of the same length divided by the actual ogive
   * radius, with R_T = L̂_N² + 1/4 calibres for the nose length L̂_N
   * extended to a point (ARBRL-TR-02293, Eq. 20).
   */
  readonly headshape: number;
  /** The boundary-layer assumption for skin friction. */
  readonly boundaryLayer: BoundaryLayer;
  /**
   * Boattail (or flare) length L_BT, calibres: positive and at most
   * `totalLength − noseLength`. Give together with `baseDiameter`. A
   * length of 0 with a base diameter of 1 means no boattail.
   */
  readonly boattailLength?: number;
  /** Base diameter d_B, calibres: positive. Give with `boattailLength`. */
  readonly baseDiameter?: number;
  /** Meplat diameter d_M, calibres: at least 0 and less than 1. */
  readonly meplatDiameter?: number;
  /** Rotating-band diameter d_RB, calibres: at least 1 (1: no band). */
  readonly bandDiameter?: number;
}

/**
 * The drag estimate at one Mach number. Coefficients are referred to the
 * area of a circle of the reference diameter; `total` is the sum of the
 * five components.
 */
export interface DragComponents {
  /** Mach number. */
  readonly mach: number;
  /** Total zero-yaw drag coefficient C_D0. */
  readonly total: number;
  /** Head (nose) pressure drag, including the meplat. */
  readonly head: number;
  /** Skin-friction drag. */
  readonly skinFriction: number;
  /** Rotating-band drag. */
  readonly rotatingBand: number;
  /** Boattail (or flare) pressure drag. */
  readonly boattail: number;
  /** Base drag. */
  readonly base: number;
  /**
   * Base pressure over free-stream static pressure. It can come out
   * negative, which is physically impossible, for a steep flare at high
   * Mach number (ARBRL-TR-02293, p. 29).
   */
  readonly basePressureRatio: number;
}

/**
 * A warning the estimator's source program prints for a geometry; the
 * estimate is still computed. `"noseTooShortOrBlunt"`: nose shorter than
 * 1 calibre or meplat wider than 0.5 calibre. `"boattailTooLongOrSteep"`:
 * boattail longer than 1.5 calibres or base narrower than 0.65 calibre.
 * `"other"`: a kind added to the library after this package.
 */
export type DragEstimateWarning = "noseTooShortOrBlunt" | "boattailTooLongOrSteep" | "other";

/** The result of {@link estimateDrag}. */
export interface DragEstimate {
  /** The estimate at each requested Mach number, in the order requested. */
  readonly components: readonly DragComponents[];
  /** Warnings for the geometry, if any. */
  readonly warnings: readonly DragEstimateWarning[];
  /**
   * The open interval of Mach numbers `[min, max]` left out (min is 1;
   * see {@link estimateDrag}).
   */
  readonly unverifiedMachBand: readonly [number, number];
}

/** Options for {@link estimatedDragTable}. */
export interface EstimatedDragTableOptions {
  /** Interpolation between the estimated points (default `"monotoneCubic"`). */
  readonly interpolation?: Interpolation;
  /**
   * Accept points on both sides of the unverified band, so that the table
   * fills the band by interpolation rather than by the method (default
   * `false`: such a table is refused). The interpolated values inside the
   * band can differ from the true drag by much more than the method's
   * stated uncertainty, because the band contains the transonic peak.
   */
  readonly interpolateUnverifiedBand?: boolean;
}

/**
 * One segment of a {@link Profile}. It starts where the previous segment
 * ended (or at the profile's start point) and ends at (`x`, `radius`), m.
 *
 * - `"line"`: a straight line (a cylinder or cone frustum); with `x`
 *   unchanged it is a step, a flat annular face.
 * - `"arc"`: a circular arc of radius `arcRadius` (m), bulging away from
 *   the axis (`"convex"`, like an ogive) or toward it (`"concave"`). `x`
 *   must increase, the chord must not exceed twice `arcRadius`, and the
 *   arc must be single-valued in x.
 * - `"tangentOgive"`: the convex arc whose tangent at the end point is
 *   parallel to the axis (a tangent ogive ending at a cylinder). The
 *   radius must rise, by no more than the segment's length.
 */
export type ProfileSegment =
  | { readonly kind: "line"; readonly x: number; readonly radius: number }
  | {
      readonly kind: "arc";
      readonly x: number;
      readonly radius: number;
      /** Radius of the arc itself, m. */
      readonly arcRadius: number;
      /** The side to which the arc bulges. */
      readonly curvature: "convex" | "concave";
    }
  | { readonly kind: "tangentOgive"; readonly x: number; readonly radius: number };

/**
 * The meridian profile r = f(x) of a solid of revolution about the x axis:
 * a start point and one or more segments. x (m) increases from the nose to
 * the base and never decreases; radii (m) are at least 0. Flat end faces
 * are implied at both ends. The origin of x is the caller's choice.
 */
export interface Profile {
  /** The start point (the nose end): axial coordinate and radius, m. */
  readonly start: { readonly x: number; readonly radius: number };
  /** The segments, in order. At least one must have a positive length. */
  readonly segments: readonly ProfileSegment[];
}

/**
 * A region inside a {@link Body}: an insert of another material, or a
 * cavity.
 */
export interface BodyRegion {
  /** The region's profile. */
  readonly profile: Profile;
  /**
   * Its density, kg/m³: positive. Leave it out for a cavity. (At run time
   * an explicit `undefined` or `null` is read as leaving it out, as for
   * every optional field of this package; the type offers neither.)
   */
  readonly density?: number;
}

/**
 * A body of revolution made of uniform-density regions, for
 * {@link massProperties}: an outer body and, inside it, inserts of other
 * materials (a core in a jacket, a penetrator, a polymer tip) and cavities
 * (a hollow point, a hollow base).
 *
 * The regions are added in the order given, and each replaces whatever
 * earlier material (or cavity) it occupies. Every region must lie inside
 * the outer profile, and wherever it shares a stretch of the axis with an
 * earlier region it must lie inside that one too (surfaces may touch but
 * not cross). A region may span several earlier ones along the axis, as a
 * tip does whose stem enters the front of the core; on each stretch it
 * displaces the innermost earlier region there. So list the parts from the
 * outside in: core, then what sits in the core; a cavity, then a plug or
 * tip seated in that cavity.
 */
export interface Body {
  /** The outer profile. */
  readonly profile: Profile;
  /** Density of the outer body, kg/m³: positive. */
  readonly density: number;
  /** Inserts and cavities, added in order. */
  readonly regions?: readonly BodyRegion[];
}

/** The result of {@link massProperties}, in SI units. */
export interface MassProperties {
  /** Mass, kg. */
  readonly mass: number;
  /** Volume of material (the outer body less its cavities), m³. */
  readonly volume: number;
  /** Axial coordinate of the centre of gravity, m, in the profiles' x. */
  readonly centerOfGravity: number;
  /** Distance of the centre of gravity ahead of the base, m. */
  readonly centerOfGravityFromBase: number;
  /** Moment of inertia about the axis of symmetry, kg·m². */
  readonly axialMomentOfInertia: number;
  /**
   * Moment of inertia about an axis through the centre of gravity
   * perpendicular to the axis of symmetry, kg·m².
   */
  readonly transverseMomentOfInertia: number;
}

/**
 * The identifier of a projectile with reference data. The projectiles are
 * those of three reports by R. L. McCoy of the US Army Ballistic Research
 * Laboratory, all approved for public release:
 *
 * - BRL-MR-3733 (1988), 7.62 mm match bullets: `m118Match`,
 *   `sierra190Matchking`, `sierra168International`;
 * - BRL-MR-3810 (1990), caliber .50: `ballM33`, `apiM8`,
 *   `apitM20BurntTracer`, `apitM20LiveTracer` (drag rounds only);
 * - BRL-MR-3476 (1985), 5.56 mm: `ballSs109`, `ballM855`, `tracerL110`,
 *   `tracerM856`.
 */
export type ReferenceProjectileId =
  | "m118Match"
  | "sierra190Matchking"
  | "sierra168International"
  | "ballM33"
  | "apiM8"
  | "apitM20BurntTracer"
  | "apitM20LiveTracer"
  | "ballSs109"
  | "ballM855"
  | "tracerL110"
  | "tracerM856";

/** One entry of the list of projectiles with reference data. */
export interface ReferenceProjectile {
  /** The identifier to pass to the other functions. */
  readonly id: ReferenceProjectileId;
  /** The name as the report prints it. */
  readonly name: string;
  /** The report number, such as `BRL-MR-3733`. */
  readonly reportNumber: string;
  /**
   * Number of rounds with aerodynamic coefficients and flight motion
   * parameters.
   */
  readonly rounds: number;
  /** Number of rounds of the tracer-on drag table. */
  readonly tracerDragRounds: number;
  /**
   * Whether the projectile has coefficient nodes, so that
   * `referenceSpinProperties` is available.
   */
  readonly hasCoefficientTables: boolean;
}

/** The report a reference projectile's data come from. */
export interface ReferenceSource {
  /** Report number, such as `BRL-MR-3733`. */
  readonly reportNumber: string;
  /** Title. */
  readonly title: string;
  /** Author. */
  readonly author: string;
  /** Month of publication. */
  readonly month: string;
  /** Year of publication. */
  readonly year: number;
  /** Accession number at the Defense Technical Information Center. */
  readonly dticAccession: string;
  /** The full citation. */
  readonly citation: string;
}

/**
 * A number as a report prints it: the value (the double nearest the
 * printed decimal) and the number of digits printed after the decimal
 * point, which tells how far the report resolves it (half a unit of the
 * last place).
 */
export interface PrintedNumber {
  /** The value. */
  readonly value: number;
  /** Digits printed after the decimal point. */
  readonly decimals: number;
}

/**
 * A cell of a printed table: a printed number, a cell the report leaves
 * empty (`notGiven`: the quantity could not be determined for that
 * round), or a cell that cannot be read with certainty in the scanned
 * report (`illegible`). Nothing is filled in for the last two.
 */
export type ReferenceCell =
  | { readonly status: "printed"; readonly value: number; readonly decimals: number }
  | { readonly status: "notGiven" | "illegible"; readonly value: null; readonly decimals: null };

/** A note on a printed table: a damaged digit or a printed oddity. */
export interface ReferenceNote {
  /** The table number in the report. */
  readonly table: number;
  /** The round label, or `null` for a note on the whole table. */
  readonly round: string | null;
  /** The note. */
  readonly text: string;
}

/**
 * One round (one flight) of a spark-range firing, as printed. The
 * coefficients are range values: at the yaw level of the round, not
 * reduced to zero yaw. Moment coefficients are about the centre of
 * gravity of the projectile's physical characteristics.
 */
export interface ReferenceRound {
  /** Round label as printed, without the footnote star. */
  readonly label: string;
  /** Round number. */
  readonly number: number;
  /** Whether the report marks the round as from an earlier firing. */
  readonly earlierFiring: boolean;
  /** Mach number. */
  readonly mach: number;
  /** Total angle of attack α_t, rad. */
  readonly totalYaw: number;
  /** Mach number as printed. */
  readonly printedMach: PrintedNumber;
  /** Total angle of attack as printed, degrees. */
  readonly printedTotalYawDegrees: PrintedNumber;
  /** Drag coefficient C_D at the yaw of the round. */
  readonly drag: ReferenceCell;
  /** Overturning moment coefficient C_Mα. */
  readonly overturningMoment: ReferenceCell;
  /** Lift force coefficient C_Lα. */
  readonly liftForce: ReferenceCell;
  /** Magnus moment coefficient C_Mpα. */
  readonly magnusMoment: ReferenceCell;
  /** Pitch damping moment coefficient sum C_Mq + C_Mα̇. */
  readonly pitchDamping: ReferenceCell;
  /** Normal force centre of pressure, calibres from the base. */
  readonly normalForceCenterOfPressure: ReferenceCell;
  /** Gyroscopic stability factor S_g. */
  readonly gyroscopicStability: ReferenceCell;
  /** Dynamic stability factor S_d. */
  readonly dynamicStability: ReferenceCell;
  /** Fast-arm damping rate λ_F, per calibre. */
  readonly fastDampingRate: ReferenceCell;
  /** Slow-arm damping rate λ_S, per calibre. */
  readonly slowDampingRate: ReferenceCell;
  /** Fast-arm yaw amplitude K_F (sine of the angle). */
  readonly fastYawAmplitude: ReferenceCell;
  /** Slow-arm yaw amplitude K_S (sine of the angle). */
  readonly slowYawAmplitude: ReferenceCell;
  /** Fast-arm frequency φ′_F, rad per calibre. */
  readonly fastFrequency: ReferenceCell;
  /** Slow-arm frequency φ′_S, rad per calibre. */
  readonly slowFrequency: ReferenceCell;
  /** Spin, rad per calibre; `notGiven` for reports without that column. */
  readonly spin: ReferenceCell;
  /** K_F² + K_S², or `null` where an amplitude is missing. */
  readonly meanSquaredYaw: number | null;
  /**
   * Effective squared yaw δ_e² = K_F² + K_S² + (φ′_F K_F² − φ′_S K_S²) /
   * (φ′_F − φ′_S) (BRL-MR-3733 Eq. 7; BRL-MR-3810 Eq. 8), or `null` where
   * an amplitude or frequency is missing.
   */
  readonly effectiveSquaredYaw: number | null;
  /**
   * Overturning moment coefficient reduced to zero yaw, C_Mα − C_2 δ_e²,
   * for the reports that state C_2 (BRL-MR-3733); otherwise `null`.
   */
  readonly zeroYawOverturningMoment: number | null;
  /** Notes on the round. */
  readonly notes: readonly ReferenceNote[];
}

/** One row of the tracer-on drag table of BRL-MR-3810 (Table 8). */
export interface ReferenceTracerDragRound {
  /** Round label as printed. */
  readonly label: string;
  /** Mach number. */
  readonly mach: number;
  /**
   * Total angle of attack, rad, or `null` where the report prints a star
   * (a very small yaw).
   */
  readonly totalYaw: number | null;
  /** Mach number as printed. */
  readonly printedMach: PrintedNumber;
  /** Total angle of attack as printed, degrees, or `null`. */
  readonly printedTotalYawDegrees: PrintedNumber | null;
  /** Range value of the drag coefficient. */
  readonly rangeDrag: PrintedNumber;
  /** The report's own zero-yaw drag coefficient. */
  readonly zeroYawDrag: PrintedNumber;
}

/** The measured physical characteristics of a reference projectile, SI. */
export interface ReferencePhysicalCharacteristics {
  /** The name in the report's table. */
  readonly tableName: string;
  /** Reference diameter, m. */
  readonly referenceDiameter: number;
  /** Mass, kg. */
  readonly mass: number;
  /** Centre of gravity, calibres from the base, as printed. */
  readonly centerOfGravityCalibers: number;
  /** Centre of gravity, m from the base. */
  readonly centerOfGravityFromBase: number;
  /** Axial moment of inertia, kg·m². */
  readonly axialMomentOfInertia: number;
  /** Transverse moment of inertia about the centre of gravity, kg·m². */
  readonly transverseMomentOfInertia: number;
}

/** A coefficient a report states for supersonic and subsonic speeds. */
export interface BySpeedRegime {
  /** Above Mach 1. */
  readonly supersonic: number;
  /** Below Mach 1. */
  readonly subsonic: number;
}

/**
 * How the yaw of the rounds of a node was treated:
 *
 * - `reducedToZeroYaw`: each round was reduced to zero yaw with the cubic
 *   coefficient its report states, before averaging;
 * - `noSignificantYawDependenceReported`: the printed values are used,
 *   the report finding no significant dependence on yaw;
 * - `rangeValuesBelow`: the printed range values of the rounds below
 *   `totalYaw` (rad; 6 degrees) are used without reduction, although the
 *   report (BRL-MR-3810, caliber .50) found a dependence on yaw: it gives
 *   its cubic coefficients as plots only. The limit of 6 degrees is a
 *   choice of this library, not a number from the report; it was chosen
 *   because the report's tables have no round between 5.00 and 7.34
 *   degrees. The values are biased, C_Mα low and C_Lα high, by an
 *   amount that is not known. Assuming the report's cubic yaw model, with
 *   cubic coefficients no larger than the extreme ordinates of its plots:
 *   C_Mα is low by at most 0.16 (at most 5.1 % of a node). For C_Lα the
 *   report does not say which squared yaw belongs to a range value, so
 *   the figure depends on that too: at most 0.21 (up to 13.7 % of a node)
 *   with the effective squared yaw used for the moment, and at most 0.29
 *   (up to 17.2 %) with the largest of five squared yaws formed from the
 *   printed yaw amplitudes of each round. The caliber .50 C_Lα nodes that
 *   contain rounds above about 3 degrees can be several percent too high,
 *   the worst possibly more than ten percent; use `largestTotalYaw` of a
 *   node to leave such nodes out.
 */
export type ReferenceYawReduction =
  | {
      readonly kind: "reducedToZeroYaw" | "noSignificantYawDependenceReported";
      readonly totalYaw: null;
    }
  | { readonly kind: "rangeValuesBelow"; readonly totalYaw: number };

/**
 * A measured node of a coefficient: one round, or the arithmetic mean of
 * repeat shots (rounds each within `repeatShotMachWidth` in Mach number
 * of the next, in order of Mach number; a chain of such rounds is one
 * node, so a node can span more than that value).
 *
 * Two numbers in the forming of nodes are choices of this library and
 * are printed in no report: `repeatShotMachWidth` (0.05) and, for the
 * caliber .50 projectiles, the limit of 6 degrees of total yaw: only
 * rounds below it are used, so a round at exactly 6 degrees or more is
 * left out ({@link ReferenceYawReduction}). Each node
 * names its rounds, so other choices can be applied to the rounds.
 */
export interface ReferenceNode {
  /** Mach number: the mean of the rounds. */
  readonly mach: number;
  /** The coefficient: the mean of the rounds. */
  readonly value: number;
  /** Number of rounds. */
  readonly count: number;
  /** Lowest value among the rounds. */
  readonly lowest: number;
  /** Highest value among the rounds. */
  readonly highest: number;
  /** Lowest Mach number among the rounds. */
  readonly lowestMach: number;
  /** Highest Mach number among the rounds. */
  readonly highestMach: number;
  /** Labels of the rounds, in order of Mach number. */
  readonly rounds: readonly string[];
  /** How the yaw of the rounds was treated. */
  readonly yawReduction: ReferenceYawReduction;
  /**
   * Largest effective squared yaw among the rounds, or `null` if it
   * cannot be computed for every round.
   */
  readonly largestEffectiveSquaredYaw: number | null;
  /**
   * Largest total angle of attack that the report prints for a round of
   * the node, rad. Available for every node; use it to leave out nodes
   * measured at a larger yaw than wanted.
   */
  readonly largestTotalYaw: number;
}

/**
 * Everything held for one reference projectile. These are measurements:
 * they scatter from round to round and cover only the Mach numbers that
 * were fired.
 */
export interface ReferenceData {
  /** The identifier. */
  readonly id: ReferenceProjectileId;
  /** The name as the report prints it. */
  readonly name: string;
  /** The report. */
  readonly source: ReferenceSource;
  /** The measured physical characteristics. */
  readonly physicalCharacteristics: ReferencePhysicalCharacteristics;
  /** The rounds as printed, in the order of the report's tables. */
  readonly rounds: readonly ReferenceRound[];
  /** The rows of the tracer-on drag table (`apitM20LiveTracer` only). */
  readonly tracerDragRounds: readonly ReferenceTracerDragRound[];
  /** Notes on the tables: damaged digits and printed oddities. */
  readonly notes: readonly ReferenceNote[];
  /**
   * The yaw drag coefficient C_Dδ² the report states (BRL-MR-3476), or
   * `null`. It is not applied to the printed drag coefficients.
   */
  readonly yawDragCoefficient: BySpeedRegime | null;
  /**
   * The cubic overturning moment coefficient C_2 the report states
   * (BRL-MR-3733), or `null`.
   */
  readonly overturningMomentCubicCoefficient: BySpeedRegime | null;
  /**
   * The measured nodes of the overturning moment coefficient C_Mα and of
   * the lift force coefficient C_Lα, in order of Mach number, or `null`
   * for a projectile without any.
   */
  readonly nodes: {
    readonly overturningMoment: readonly ReferenceNode[];
    readonly liftForce: readonly ReferenceNode[];
  } | null;
  /**
   * The largest gap in Mach number between two neighbouring rounds (in
   * order of Mach number) that still joins them into one node (0.05). A
   * choice of this library, not a number from a report.
   */
  readonly repeatShotMachWidth: number;
}

/**
 * The spin properties of a reference projectile: the measured mass
 * properties with the `overturningMoment` and `liftForce` tables (linear
 * interpolation between the measured nodes), and no other table.
 */
export type ReferenceSpinProperties = SpinProperties & {
  readonly overturningMoment: CoefficientTable;
  readonly liftForce: CoefficientTable;
};

/**
 * The dimensions of the dimensioned sketch of a reference projectile in
 * its report, in calibres, with the figure and printed page they are
 * taken from. These are six numbers of a drawing, not a profile. A
 * dimension a sketch does not give is `null`. Experimental.
 */
export interface ReferenceExternalShape {
  /** The number of the figure in the report. */
  readonly figure: number;
  /** The printed page of the figure. */
  readonly page: number;
  /** Total length, calibres. */
  readonly totalLengthCalibers: number;
  /** Nose length, calibres. */
  readonly noseLengthCalibers: number;
  /** Radius of the ogive, calibres. */
  readonly ogiveRadiusCalibers: number;
  /** Meplat diameter, calibres, or `null`. */
  readonly meplatDiameterCalibers: number | null;
  /** Boattail length, calibres. */
  readonly boattailLengthCalibers: number;
  /** Boattail angle, rad, or `null`. */
  readonly boattailAngle: number | null;
  /**
   * Centre of gravity, calibres from the nose tip: the total length of
   * the sketch minus the measured distance from the base.
   */
  readonly centerOfGravityFromNoseCalibers: number;
}

/**
 * The caller's own projectile for {@link borrowCoefficients}: the geometry
 * of the drag estimator and the centre of gravity. Experimental.
 */
export interface OwnProjectile {
  /** The geometry (lengths in calibres, the reference diameter in m). */
  readonly geometry: ProjectileGeometry;
  /** Centre of gravity, m from the base: more than 0 and less than the total length. */
  readonly centerOfGravityFromBase: number;
}

/**
 * The differences between the caller's projectile and a reference: the
 * caller's value minus the reference's, lengths in calibres of each body.
 * Experimental.
 */
export interface ShapeDifferences {
  /** Total length, calibres. */
  readonly totalLengthCalibers: number;
  /** Nose length, calibres. */
  readonly noseLengthCalibers: number;
  /** Boattail length, calibres. */
  readonly boattailLengthCalibers: number;
  /** Boattail angle, rad; `null` where one of the two bodies has no angle to compare. */
  readonly boattailAngle: number | null;
  /** Meplat diameter, calibres; `null` where the reference's sketch gives none. */
  readonly meplatDiameterCalibers: number | null;
  /** Ogive radius, calibres; `null` for a conical nose. */
  readonly ogiveRadiusCalibers: number | null;
  /** The caller's reference diameter divided by the reference's. */
  readonly diameterRatio: number;
  /** The shift of the centre of gravity, calibres, positive toward the tail. */
  readonly centerOfGravityShift: number;
  /** The caller's centre of gravity, calibres from the nose tip. */
  readonly ownCenterOfGravityFromNoseCalibers: number;
  /** The reference's centre of gravity, calibres from the nose tip. */
  readonly referenceCenterOfGravityFromNoseCalibers: number;
}

/**
 * A statement about borrowed coefficients that the caller should know.
 * Lengths are in calibres and angles in radians. Experimental.
 *
 * The `…OutsideStudy` kinds say that a difference between the two bodies
 * is larger than any within a group of similar projectiles of the
 * reference data (`studySpan`; see {@link BORROW_STUDY_SPANS}). They say
 * how far that comparison looked. **They are not statements about
 * accuracy**: a difference inside every span does not make the borrowed
 * coefficients right, and nothing is refused because of one outside.
 *
 * - `differentDiameter`: the diameters differ by more than 0.005 mm; no
 *   correction for diameter or Reynolds number is made.
 * - `boattailShapeNotComparable`: one of the two has no boattail angle.
 * - `referenceNodesNotReducedToZeroYaw`: the reference's nodes are range
 *   values at yaw (the caliber .50 projectiles), biased by it.
 * - `singleRoundNodes`: `count` nodes behind the table of `coefficient`
 *   are single rounds, with the scatter of one flight.
 * - `largestNodeGap`: the widest gap in Mach number between neighbouring
 *   nodes behind the table of `coefficient`, which a straight line spans.
 *   Always present for both coefficients.
 */
export type BorrowWarning =
  | {
      readonly kind:
        | "totalLengthDifferenceOutsideStudy"
        | "noseLengthDifferenceOutsideStudy"
        | "boattailLengthDifferenceOutsideStudy"
        | "boattailAngleDifferenceOutsideStudy"
        | "meplatDifferenceOutsideStudy"
        | "ogiveRadiusDifferenceOutsideStudy";
      /** The caller's value minus the reference's. */
      readonly difference: number;
      /** The span of the comparison. */
      readonly studySpan: number;
    }
  | { readonly kind: "centerOfGravityShiftOutsideStudy"; readonly shift: number; readonly studySpan: number }
  | { readonly kind: "differentDiameter"; readonly ratio: number }
  | { readonly kind: "boattailShapeNotComparable" }
  | { readonly kind: "referenceNodesNotReducedToZeroYaw" }
  | { readonly kind: "singleRoundNodes"; readonly coefficient: CoefficientName; readonly count: number }
  | {
      readonly kind: "largestNodeGap";
      readonly coefficient: CoefficientName;
      readonly from: number;
      readonly to: number;
    }
  | { readonly kind: "other" };

/**
 * The lift force and overturning moment coefficients of a reference
 * projectile, taken over for the caller's projectile
 * ({@link borrowCoefficients}). Experimental.
 */
export interface BorrowedCoefficients {
  /** The identifier of the reference. */
  readonly reference: ReferenceProjectileId;
  /** The name of the reference as its report prints it. */
  readonly referenceName: string;
  /**
   * The shift of the centre of gravity the overturning moment was
   * transferred by: the caller's position minus the reference's, both in
   * calibres from the nose tip, positive toward the tail.
   */
  readonly shift: number;
  /** The lowest and highest Mach number of the borrowed tables. Nothing exists outside. */
  readonly machRange: Pair;
  /** Lift force coefficient C_Lα: the reference's measured nodes, unchanged. */
  readonly liftForce: CoefficientTable;
  /** Overturning moment coefficient C_Mα, transferred to the caller's centre of gravity. */
  readonly overturningMoment: CoefficientTable;
  /**
   * The reference's normal force coefficient C_Nα used in the transfer:
   * its lift force nodes plus the mean printed drag coefficient of the
   * same rounds (measured at the yaw of the rounds). Marked as borrowed,
   * so that a moment transferred with it is marked.
   */
  readonly normalForce: CoefficientTable;
  /**
   * The nodes of the reference that the borrowed tables rest on: those
   * inside the Mach range and the node bounding it beyond each end.
   */
  readonly nodes: {
    readonly overturningMoment: readonly ReferenceNode[];
    readonly liftForce: readonly ReferenceNode[];
  };
  /** The differences between the two bodies. */
  readonly differences: ShapeDifferences;
  /** The radius of the ogive of the caller's nose, calibres, or `null` for a conical nose. */
  readonly ownOgiveRadiusCalibers: number | null;
  /** What the caller should know. */
  readonly warnings: readonly BorrowWarning[];
  /**
   * Whether no difference is outside the spans of the comparison and the
   * diameters agree. **It says nothing about accuracy.**
   */
  readonly withinStudySpan: boolean;
}

/**
 * Projectile geometry for {@link estimateSpin73}, as the SPIN-73 method
 * describes it. The reference diameter is in metres; every other length is
 * in calibres (multiples of the reference diameter). The method has no
 * input for the base diameter of a boattail or the ogive radius that
 * these coefficients use. The report also limits the meplat and rotating
 * band diameters; they are checked only if you give them.
 */
export interface Spin73Geometry {
  /**
   * Reference diameter, m: positive. It does not enter the coefficients;
   * it marks geometries outside the 20 mm to 175 mm of the report's
   * comparison cases.
   */
  readonly referenceDiameter: number;
  /** Total length, nose tip to base, calibres: 2.5 to 10. */
  readonly totalLength: number;
  /**
   * Nose length, nose tip to the start of the cylinder (the actual,
   * truncated length), calibres: 1.2 to 5.5 and at most the total length.
   */
  readonly noseLength: number;
  /**
   * Boattail length, calibres: 0 to 2 and at most `totalLength −
   * noseLength`. Omitted or 0: a square base.
   */
  readonly boattailLength?: number;
  /**
   * Centre of gravity, calibres aft of the nose tip: more than 0 and less
   * than the total length.
   */
  readonly centerOfGravity: number;
  /**
   * Meplat diameter, calibres: 0 to 0.35 (the report's limit). It enters
   * no coefficient; when given it is checked, and a meplat wider than
   * 0.26 (the widest of the report's comparison cases) raises a warning.
   * Omitted: not checked.
   */
  readonly meplatDiameter?: number;
  /**
   * Rotating band diameter, calibres: 1 to 1.06 (the report's limit). It
   * enters no coefficient; when given it is checked, and a band wider
   * than 1.05 (the widest of the report's comparison cases) raises a
   * warning. Omitted: not checked.
   */
  readonly bandDiameter?: number;
}

/** A coefficient that {@link estimateSpin73} estimates. */
export type Spin73Coefficient = "spinDamping" | "magnusForce" | "magnusMoment" | "pitchDamping";

/**
 * A geometry outside the span of the cases the SPIN-73 report compares its
 * method with; the estimate is still computed. `"caliberOutsideComparisons"`:
 * reference diameter outside 20 mm to 175 mm (every small-arms bullet).
 * `"lengthOutsideComparisons"`: total length below 3.8 calibres.
 * `"noseOutsideComparisons"`: nose length below 1.6 calibres.
 * `"boattailOutsideComparisons"`: boattail longer than 1 calibre.
 * `"meplatOutsideComparisons"`: stated meplat wider than 0.26 calibre.
 * `"bandOutsideComparisons"`: stated band wider than 1.05 calibres.
 * `"other"`: a kind added to the library after this package.
 */
export type Spin73Warning =
  | "caliberOutsideComparisons"
  | "lengthOutsideComparisons"
  | "noseOutsideComparisons"
  | "boattailOutsideComparisons"
  | "meplatOutsideComparisons"
  | "bandOutsideComparisons"
  | "other";

/**
 * The SPIN-73 estimate at one Mach number, in this library's conventions
 * (coefficients per pd/V and qd/V: half the values the report prints, which
 * are per pd/2V and qd/2V). `null` marks a value the estimator does not
 * provide; see {@link estimateSpin73}.
 */
export interface Spin73Node {
  /** Mach number, one of {@link SPIN73_MACH_NUMBERS}. */
  readonly mach: number;
  /**
   * Spin damping moment coefficient C_lp; negative. The factor ½ follows
   * from the report's printed definition; the factor and sign are also
   * reproduced by the dynamic stability factors the report prints for its
   * one sample case with mass properties, conditionally on input digits
   * that are doubtful in the available copy of the report. The report
   * gives no probable error for it.
   */
  readonly spinDamping: number;
  /**
   * Magnus force coefficient C_Npα; negative. The factor ½ follows from
   * the report's printed definition. The report states no sign convention:
   * the sign is inferred from the report's relation between the Magnus
   * moment, its centre of pressure and the Magnus force. Used by the
   * Bradley and Lieske–Reiter yaw of repose and by the
   * six-degree-of-freedom model. The report gives no probable error for
   * it. Its boattail term has been checked against the report's sample
   * cases only conditionally on input digits that are doubtful in the
   * available copy of the report.
   */
  readonly magnusForce: number;
  /**
   * Centre of pressure of the Magnus force at small yaw (the report
   * labels it "at 1° yaw or less"), calibres aft of the nose tip; `null`
   * for a body longer than 6 calibres. Checked against the report's
   * sample cases only conditionally on input digits that are doubtful in
   * the available copy of the report.
   */
  readonly magnusCenterOfPressure: number | null;
  /**
   * Magnus moment coefficient C_Mpα about the centre of gravity at small
   * yaw; `null` for a body longer than 6 calibres. The report labels it
   * the "zero yaw" coefficient. Not valid at larger yaw: in the report's
   * own sample outputs the value at 5° can have the opposite sign. Checked against the report's sample cases only
   * conditionally on input digits that are doubtful in the available copy
   * of the report.
   */
  readonly magnusMoment: number | null;
  /**
   * Pitch damping moment coefficient sum C_Mq + C_Mα̇; negative when it
   * damps; `null` for a boattailed body from Mach 1.1 to 2.5. The report
   * does not say that its damping moment coefficient is the sum; it is
   * taken as the sum by its role in the report's stability formulas. For
   * a boattailed body it has been checked against the report's sample
   * cases only conditionally on input digits that are doubtful in the
   * available copy of the report.
   */
  readonly pitchDamping: number | null;
}

/**
 * The SPIN-73 estimate at one Mach number as the report's program prints
 * it: in the report's normalisation (per pd/2V and qd/2V, twice the values
 * of a {@link Spin73Node}), under the report's column names. For
 * comparison with the report's tables only.
 */
export interface Spin73ReportRow {
  /** Mach number. */
  readonly mach: number;
  /** Magnus force coefficient `CYPA`. */
  readonly cypa: number;
  /** Magnus centre of pressure at small yaw `CPF`, calibres from the nose. */
  readonly cpf: number | null;
  /** Magnus moment coefficient at small yaw `CNPA`. */
  readonly cnpa: number | null;
  /** Damping moment coefficient `CMQ`. */
  readonly cmq: number | null;
  /** Spin deceleration coefficient `CLP`. */
  readonly clp: number;
}

/** The result of {@link estimateSpin73}. */
export interface Spin73Estimate {
  /**
   * The estimate at each of the 17 Mach numbers of
   * {@link SPIN73_MACH_NUMBERS}, in increasing order. This is all the
   * method defines.
   */
  readonly nodes: readonly Spin73Node[];
  /** The same estimate in the report's normalisation. */
  readonly reportRows: readonly Spin73ReportRow[];
  /** Where the geometry is outside the report's comparison cases. */
  readonly warnings: readonly Spin73Warning[];
  /**
   * Whether there is no warning. It says nothing about the accuracy of the
   * estimate.
   */
  readonly withinComparisonRanges: boolean;
  /**
   * For each coefficient, the closed Mach intervals `[first, last]` over
   * which it is provided (runs of consecutive Mach numbers of the grid);
   * empty when it is not provided at all.
   */
  readonly availableMachRanges: Readonly<Record<Spin73Coefficient, readonly Pair[]>>;
}

/** Options for {@link spin73CoefficientTable}. */
export interface Spin73TableOptions {
  /** Interpolation between the estimated points (default `"monotoneCubic"`). */
  readonly interpolation?: Interpolation;
  /**
   * A closed Mach interval `[min, max]`: the table then holds only the
   * Mach numbers of the grid inside it (at least two). Omitted: all 17.
   */
  readonly machRange?: Pair;
}

/**
 * A probable error of the SPIN-73 fit at one Mach number, as printed in
 * the report's Table 1, in the report's normalisation (twice the scale of
 * a {@link Spin73Node}). "Probable error" is the report's term; the report
 * does not define it.
 */
export interface Spin73ProbableError {
  /** Mach number of the table row. */
  readonly mach: number;
  /** The probable error as printed (per pd/2V or qd/2V). */
  readonly probableError: number;
  /** Number of data points of the fit at that Mach number, as printed. */
  readonly dataPoints: number;
}

/**
 * The scatter of repeat shots of a coefficient of a reference projectile:
 * the pooled standard deviation of the rounds about the means of their
 * nodes. See {@link referenceRepeatShotScatter}.
 */
export interface RepeatShotScatter {
  /** The pooled standard deviation, in the coefficient's units. */
  readonly standardDeviation: number;
  /** Its degrees of freedom: the sum of (rounds − 1) over the nodes of at least two rounds. */
  readonly degreesOfFreedom: number;
  /** The number of nodes of at least two rounds. */
  readonly nodes: number;
  /** The number of rounds in those nodes. */
  readonly rounds: number;
}

/**
 * Projectile geometry for {@link estimateMoore72}, in one of four forms.
 * The estimator is offered for one class of body: a nose that starts at a
 * flat meplat and rises to the cylinder, one cylindrical afterbody (more
 * than 0.01 and at most 8 calibres), and one conical boattail (at least
 * 0.02 calibre long and steeper than one degree). The reference diameter
 * is the diameter of the cylinder; a calibre is one reference diameter.
 *
 * - `"profile"`: the exact profile (m), made of a start point at a radius
 *   above 0 (the meplat), one nose segment (a line or an arc), one line at
 *   the largest radius (the cylinder) and one line narrowing to the base.
 *   The slope at the end of the nose and the nose volume are exact.
 *   `centerOfGravity` is the axial coordinate of the centre of gravity in
 *   the coordinate of the profile, m (as `massProperties` gives it).
 * - `"geometry"`: the drag estimator's description of the body, which must
 *   have a meplat and a boattail and no rotating band.
 * - `"points"`: a table of `[x, radius]` points in calibres, x increasing
 *   from the meplat: `nosePointCount` points (at least 5) along the nose
 *   from the edge of the meplat to the start of the cylinder (radius
 *   exactly 0.5), then the end of the cylinder (radius exactly 0.5), then
 *   the base. The slope and volume are those of the source report's own
 *   five-point interpolation of the points.
 * - `"dimensions"`: the numbers the method reads, stated directly. The
 *   shape is not checked: you assert the body is of the class above.
 *
 * `centerOfGravityCalibers` is in calibres aft of the meplat face (of the
 * first point, for `"points"`).
 */
export type Moore72Geometry =
  | { readonly kind: "profile"; readonly profile: Profile; readonly centerOfGravity: number }
  | {
      readonly kind: "geometry";
      readonly geometry: ProjectileGeometry;
      readonly centerOfGravityCalibers: number;
    }
  | {
      readonly kind: "points";
      /** Reference diameter, m: positive. It does not enter the coefficients. */
      readonly referenceDiameter: number;
      readonly points: readonly Pair[];
      readonly nosePointCount: number;
      readonly centerOfGravityCalibers: number;
    }
  | {
      readonly kind: "dimensions";
      /** Reference diameter, m: positive. It does not enter the coefficients. */
      readonly referenceDiameter: number;
      /** Nose length, meplat face to the start of the cylinder, calibres. */
      readonly noseLength: number;
      /**
       * Tangent of the angle between the profile and the axis at the aft
       * end of the nose: 0 for a nose that meets the cylinder tangentially.
       */
      readonly noseEndSlope: number;
      /** Nose volume, cubic calibres: at most π/4 times the nose length. */
      readonly noseVolume: number;
      /** Afterbody (cylinder) length, calibres: more than 0.01, at most 8. */
      readonly afterbodyLength: number;
      /** Boattail length, calibres: at least 0.02. */
      readonly boattailLength: number;
      /** Actual base diameter, calibres. */
      readonly baseDiameter: number;
      readonly centerOfGravityCalibers: number;
      /** Meplat diameter, calibres; it enters no coefficient, only a warning. */
      readonly meplatDiameter?: number;
    };

/** A coefficient that {@link moore72CoefficientTable} tabulates. */
export type Moore72Coefficient = "liftForce" | "overturningMoment";

/**
 * A condition under which a Moore 1972 estimate is outside what the source
 * report states or shows; the estimate is still computed.
 *
 * - `"boattailAngleLimited"`: the boattail is steeper than the method
 *   credits (its slope less one degree is beyond −0.0872, five degrees),
 *   so `usedSlope` was used and the estimate does not depend on the actual
 *   angle. Every usual small-arms boattail raises this.
 * - `"noseShorterThanFitted"`: nose shorter than 1.5 calibres, the limit
 *   the report states for its nose term.
 * - `"meplatLargerThanFitted"`: meplat wider than 0.5 calibre. The
 *   report's limit is stated for spherically blunted cones and is applied
 *   to the meplat by analogy.
 * - `"afterbodyBeyondFigure"`: afterbody longer than 7 calibres, where the
 *   report's figure ends.
 * - `"aboveSampleMachSpan"`: raised by every estimate. Above Mach `above`
 *   (1.05) and up to `to` (1.18) no printed result of the report checks
 *   the estimator, and its comparison with measured small-arms
 *   coefficients is at its worst.
 * - `"other"`: a kind added to the library after this package.
 */
export type Moore72Warning =
  | { readonly kind: "boattailAngleLimited"; readonly givenSlope: number; readonly usedSlope: number }
  | { readonly kind: "noseShorterThanFitted"; readonly noseLength: number }
  | { readonly kind: "meplatLargerThanFitted"; readonly meplatDiameter: number }
  | { readonly kind: "afterbodyBeyondFigure"; readonly afterbodyLength: number }
  | { readonly kind: "aboveSampleMachSpan"; readonly above: number; readonly to: number }
  | { readonly kind: "other" };

/**
 * The Moore 1972 estimate at one Mach number, at zero yaw. Slopes are per
 * radian, referred to the area π d²/4 and the diameter d of the cylinder.
 */
export interface Moore72Node {
  /** Mach number. */
  readonly mach: number;
  /** Normal-force coefficient slope C_Nα: the sum of the three terms below. */
  readonly normalForceSlope: number;
  /**
   * Centre of pressure of the normal force, calibres aft of the meplat
   * face. It can be negative (ahead of the nose) near Mach 0.9 to 1.0,
   * because the boattail term is a negative force far aft.
   */
  readonly centerOfPressure: number;
  /** Pitching-moment coefficient slope about the meplat face, nose-up positive. */
  readonly pitchingMomentSlopeAboutNose: number;
  /**
   * Overturning moment coefficient slope C_Mα about the centre of gravity,
   * in this library's convention: C_Nα times the distance of the centre
   * of gravity aft of the centre of pressure.
   */
  readonly overturningMomentSlope: number;
  /** Nose term of the normal-force slope. */
  readonly noseNormalForceSlope: number;
  /** Afterbody term; exactly 0 below Mach 0.4, by the method's definition. */
  readonly afterbodyNormalForceSlope: number;
  /** Boattail term; negative. */
  readonly boattailNormalForceSlope: number;
  /** Whether the Mach number is within the report's sample output (0.5 to 1.05). */
  readonly withinSampleMachSpan: boolean;
}

/** The body as the Moore 1972 estimator reads it; lengths in calibres. */
export interface Moore72GeometrySummary {
  /** Reference diameter, m. */
  readonly referenceDiameter: number;
  readonly totalLength: number;
  readonly noseLength: number;
  /** Slope of the profile at the aft end of the nose. */
  readonly noseEndSlope: number;
  /** Nose volume, cubic calibres. */
  readonly noseVolume: number;
  readonly afterbodyLength: number;
  readonly boattailLength: number;
  /** Base diameter as given. */
  readonly baseDiameter: number;
  /** Slope of the boattail cone as given (negative). */
  readonly boattailSlope: number;
  /** Base diameter after the method's effective-boattail rule. */
  readonly effectiveBaseDiameter: number;
  /** Boattail slope after that rule: at least −0.0872. */
  readonly effectiveBoattailSlope: number;
  /** Centre of gravity, calibres aft of the meplat face. */
  readonly centerOfGravity: number;
  /** Meplat diameter; `null` if not stated. */
  readonly meplatDiameter: number | null;
}

/** The result of {@link estimateMoore72}. */
export interface Moore72Estimate {
  /** The body as the estimator reads it. */
  readonly geometry: Moore72GeometrySummary;
  /**
   * The estimate at each Mach number of the library's grid for this
   * estimator, 1162 Mach numbers from 0 to 1.18 in increasing order:
   * every 0.00125, closer near Mach 1 and on both sides of each Mach
   * number where the estimate changes slope.
   */
  readonly nodes: readonly Moore72Node[];
  /** Never empty: `"aboveSampleMachSpan"` is always present. */
  readonly warnings: readonly Moore72Warning[];
  /** The closed Mach interval of the estimator: `[0, 1.18]`. */
  readonly machRange: Pair;
  /** The closed Mach interval of the report's sample output: `[0.5, 1.05]`. */
  readonly sampleMachSpan: Pair;
}

/** Options for {@link moore72CoefficientTable}. */
export interface Moore72TableOptions {
  /**
   * The projectile the trajectory is computed with: its drag model, its
   * ballistic coefficient (or mass, diameter and form factor) and its
   * `spin`, of which the mass and the diameter are used. Required for
   * `"liftForce"` (C_Lα = C_Nα − C_D0), whose drag is the projectile's
   * own zero-yaw drag coefficient C_D,ref(M) m/(C d²), the one the
   * trajectory applies: for a standard drag function that is the
   * function times the projectile's form factor. A drag model alone is
   * not accepted. The coefficient tables of `spin` are not read. The
   * diameter of `spin` must be the reference diameter of the geometry.
   */
  readonly projectile?: Projectile;
  /**
   * The speed of sound, m/s. Required for `"liftForce"` when the
   * ballistic coefficient has velocity bands, because the band then
   * depends on the airspeed (Mach number times speed of sound); the
   * table is exact for this speed of sound only. Without bands it has
   * no effect.
   */
  readonly speedOfSound?: number;
  /**
   * Interpolation between the estimated points (default
   * `"monotoneCubic"`). A `"liftForce"` table must be `"linear"` when
   * the projectile's drag steps inside it: with a velocity band bound of
   * the ballistic coefficient there, or with the `"ingalls"` or
   * `"smallSphere"` drag model.
   */
  readonly interpolation?: Interpolation;
}
