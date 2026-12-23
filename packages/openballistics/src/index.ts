// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

/**
 * OpenBallistics: an exterior ballistics solver for small arms, compiled
 * to WebAssembly from the Rust library of the same name.
 *
 * Call {@link init} once before any other function. Every number passed
 * in or returned is in SI units (metres, seconds, kilograms, radians,
 * kelvin, pascals); the {@link units} helpers convert customary units.
 *
 * Results are approximate simulations of a physical model. Verify them
 * independently before any real-world use.
 *
 * @packageDocumentation
 */

import wasmInit, * as wasm from "../wasm/openballistics_wasm.js";
import { InvalidInputError, OpenBallisticsError, fromThrown } from "./errors.js";
import { fromFeetPerSecond, fromPoundsPerCubicFoot } from "./units.js";
import type {
  AerodynamicCoefficients,
  AerodynamicJump,
  Air,
  Atmosphere,
  Body,
  BorrowedCoefficients,
  CoefficientOrigins,
  CoefficientTerm,
  Interpolation,
  OwnProjectile,
  ReferenceExternalShape,
  DragEstimate,
  DragModel,
  EstimatedDragTableOptions,
  ErrorBudget,
  Estimate,
  ExpectedPrecision,
  Impact,
  Lead,
  LiftMomentCorrection,
  MassProperties,
  MillerEstimate,
  MillerStability,
  MillerTwistEstimate,
  MonteCarloResult,
  Sensitivity,
  TruingConfiguration,
  TruingResult,
  TruingSettings,
  UncertaintyAnalysis,
  VelocityAt,
  LinearStability,
  MuzzleConditions,
  MuzzleVelocityRelation,
  Profile,
  Projectile,
  ProjectileGeometry,
  ReferenceData,
  ReferenceProjectile,
  ReferenceProjectileId,
  ReferenceSpinProperties,
  Shot,
  Moore72Coefficient,
  Moore72Estimate,
  Moore72Geometry,
  Moore72Node,
  Moore72TableOptions,
  Pair,
  Spin73Coefficient,
  Spin73Estimate,
  Spin73Geometry,
  Spin73ProbableError,
  Spin73TableOptions,
  CoefficientTable,
  CoefficientName,
  CoefficientUncertainty,
  RepeatShotScatter,
  SpinProperties,
  StabilityParameters,
  TrajectoryPoint,
  Twist,
  ZeroOffset,
  ZeroSolution,
} from "./types.js";

export * as units from "./units.js";
export { VERSION } from "./version.js";
export {
  ConvergenceError,
  InvalidInputError,
  NotAvailableError,
  OpenBallisticsError,
  OutOfRangeError,
  TrajectoryError,
} from "./errors.js";
export type { ErrorDetails, ErrorKind } from "./errors.js";
export type * from "./types.js";

/**
 * Where to load the WebAssembly module from: a URL or path string, a
 * `URL`, a `Request` or `Response` (or a promise of one), the module's
 * bytes, or a compiled `WebAssembly.Module`.
 */
export type WasmSource =
  | string
  | URL
  | Request
  | Response
  | Promise<Response>
  | ArrayBuffer
  | ArrayBufferView
  | WebAssembly.Module;

/** Options for {@link init}. */
export interface InitOptions {
  /**
   * The WebAssembly module. By default it is read from the package's own
   * `wasm` directory: with `fs` in Node, with `fetch` elsewhere. Bundlers
   * that do not copy assets referenced by `new URL(…, import.meta.url)`
   * need the URL of the emitted `openballistics_wasm_bg.wasm` file here
   * (it is exported as `openballistics/openballistics_wasm_bg.wasm`).
   */
  readonly wasm?: WasmSource;
}

let ready = false;
let loading: Promise<void> | undefined;

function isNode(): boolean {
  const p = (globalThis as { process?: { versions?: { node?: string } } }).process;
  return typeof p?.versions?.node === "string";
}

async function load(source: WasmSource | undefined): Promise<void> {
  let input: WasmSource | undefined = source;
  if (input === undefined) {
    const url = new URL("../wasm/openballistics_wasm_bg.wasm", import.meta.url);
    if (isNode() && url.protocol === "file:") {
      // A computed specifier keeps browser bundlers from resolving it.
      const specifier = "node:fs/promises";
      const fs = (await import(specifier)) as { readFile(path: URL): Promise<Uint8Array> };
      input = await fs.readFile(url);
    } else {
      input = url;
    }
  }
  await wasmInit({ module_or_path: input });
}

/**
 * Loads and instantiates the WebAssembly module. Call it once, and await
 * it, before calling any other function. Calling it again returns the same
 * promise; after a failure it may be called again to retry.
 *
 * @throws The loading error if the module cannot be fetched or compiled.
 */
export function init(options: InitOptions = {}): Promise<void> {
  if (loading === undefined) {
    loading = load(options.wasm).then(
      () => {
        ready = true;
      },
      (error: unknown) => {
        loading = undefined;
        throw error;
      },
    );
  }
  return loading;
}

/** Whether {@link init} has completed. */
export function isInitialized(): boolean {
  return ready;
}

function call<T>(f: () => unknown): T {
  if (!ready) {
    throw new OpenBallisticsError(
      { kind: "NotInitialized" },
      "openballistics is not initialized: await init() before calling other functions",
    );
  }
  try {
    return f() as T;
  } catch (thrown) {
    throw fromThrown(thrown);
  }
}

/**
 * Computes the trajectory of a shot and reports it at the given distances
 * along the line of sight.
 *
 * The equations of motion are the point-mass model of R. L. McCoy,
 * *Modern Exterior Ballistics*, Ch. 8, §8.2 (drag, gravity and wind in
 * three dimensions, at any elevation), integrated with fourth-order
 * Runge–Kutta. Each requested range is landed on exactly, not
 * interpolated. The model uses a flat earth with constant gravity by
 * default, or WGS 84 normal gravity at the projectile's position with
 * `normalGravity`; the Coriolis acceleration of the rotating earth, the spin rate and stability
 * factors, and the aerodynamic jump are added when the shot asks for them.
 *
 * @param shot - The shot.
 * @param ranges - Distances along the line of sight, m: finite,
 *   non-negative and strictly increasing. 0 reports the muzzle.
 * @returns One {@link TrajectoryPoint} per range.
 * @throws {@link InvalidInputError} for invalid input,
 *   {@link OutOfRangeError} if a model is evaluated outside its range,
 *   {@link TrajectoryError} if the projectile stops moving downrange,
 *   {@link ConvergenceError} if the integration cannot complete.
 */
export function trajectory(shot: Shot, ranges: readonly number[]): TrajectoryPoint[] {
  return call(() => wasm.trajectory(shot, ranges));
}

/**
 * Finds the bore elevation and windage angles (relative to the line of
 * sight) that put the projectile at `offset` from the line of sight at
 * `distance` along it, in the shot's own conditions. The shot's own
 * `elevation` and `windage` are ignored. Newton iteration on the miss,
 * converged to 1e-9 m.
 *
 * The result is plain numbers and carries no record of where the
 * projectile's coefficient tables come from: see {@link coefficientOrigins}.
 *
 * @param shot - The shot.
 * @param distance - Zero distance along the line of sight, m.
 * @param offset - Desired point of impact relative to the line of sight, m;
 *   default the point on the line of sight.
 * @returns The bore angles, rad.
 * @throws {@link ConvergenceError} if the iteration does not converge, and
 *   any error of {@link trajectory}.
 */
export function zero(shot: Shot, distance: number, offset: ZeroOffset = {}): ZeroSolution {
  return call(() => wasm.zero(shot, distance, offset));
}

/**
 * Finds the distances along the line of sight in (0, `maxRange`] at which
 * the path, with the shot's own bore angles, crosses the line
 * `heightOffset` above the line of sight: typically the near and far zero.
 * Crossings closer together than `maxRange`/1000 can be missed.
 *
 * The result is plain numbers and carries no record of where the
 * projectile's coefficient tables come from: see {@link coefficientOrigins}.
 *
 * @param shot - The shot.
 * @param maxRange - Largest distance searched, m.
 * @param heightOffset - Height of the line crossed above the line of
 *   sight, m; default 0.
 * @returns The crossing distances, m, nearest first (possibly empty).
 * @throws {@link ConvergenceError} if a refinement does not converge, and
 *   any error of {@link trajectory}.
 */
export function zeroRanges(shot: Shot, maxRange: number, heightOffset = 0): number[] {
  return call(() => wasm.zeroRanges(shot, maxRange, heightOffset));
}

/**
 * Finds the lead on a target crossing the line of sight at constant
 * speed, with the shot's elevation held fixed. The rifle must not be
 * canted; motion along the line of sight is not modelled.
 *
 * The result is plain numbers and carries no record of where the
 * projectile's coefficient tables come from: see {@link coefficientOrigins}.
 *
 * @param shot - The shot.
 * @param distance - Target distance along the line of sight, m.
 * @param targetVelocity - Target speed across the line of sight, m/s
 *   (positive to the right).
 * @returns The lead.
 * @throws {@link ConvergenceError} if the iteration does not converge, and
 *   any error of {@link trajectory}.
 */
export function lead(shot: Shot, distance: number, targetVelocity: number): Lead {
  return call(() => wasm.lead(shot, distance, targetVelocity));
}

/**
 * Converts a ballistic coefficient from one drag reference to another at a
 * Mach number: C_to = C_from · C_D,to(M) / C_D,from(M), from equal
 * deceleration (McCoy, Ch. 6, (6.5)). Exact at that Mach number only.
 *
 * @param value - Ballistic coefficient referenced to `from`, kg/m².
 * @param from - The drag model `value` is referenced to.
 * @param to - The drag model to convert to.
 * @param mach - The Mach number at which the decelerations are equal.
 * @returns The ballistic coefficient referenced to `to`, kg/m².
 * @throws {@link OutOfRangeError} if either model is not defined at `mach`,
 *   {@link InvalidInputError} for invalid input.
 */
export function convertBallisticCoefficient(value: number, from: DragModel, to: DragModel, mach: number): number {
  return call(() => wasm.convertBallisticCoefficient(value, from, to, mach));
}

/**
 * The drag coefficient of a drag model at a Mach number.
 *
 * @param drag - The drag model.
 * @param mach - Mach number.
 * @returns The drag coefficient (dimensionless).
 * @throws {@link OutOfRangeError} outside a table's Mach range,
 *   {@link InvalidInputError} for an invalid model.
 */
export function dragCoefficient(drag: DragModel, mach: number): number {
  return call(() => wasm.dragCoefficient(drag, mach));
}

/**
 * The zero-yaw drag coefficient of the projectile itself at a Mach number
 * and an airspeed, referred to the area π d²/4 of the diameter d of its
 * `spin`: C_D = C_D,ref(M) m/(C d²), with C_D,ref the drag model's
 * coefficient, m and d the mass and diameter of `spin` and C the
 * ballistic coefficient.
 *
 * This is the drag coefficient that gives the deceleration the trajectory
 * applies. For a standard drag function (G1, G7) it is the function times
 * the projectile's form factor m/(C d²), not the function itself
 * ({@link dragCoefficient}), which is the drag of the function's reference
 * projectile.
 *
 * The airspeed only selects the band of a velocity-banded ballistic
 * coefficient (a lower bound belongs to the band above it); with a single
 * ballistic coefficient it has no effect.
 *
 * @param projectile - The projectile, with `spin` (its mass and diameter).
 * @param mach - Mach number.
 * @param airspeed - Airspeed, m/s; finite and at least 0.
 * @returns The drag coefficient (dimensionless).
 * @throws {@link InvalidInputError} without `spin` or for an invalid
 *   airspeed or projectile; {@link OutOfRangeError} outside the drag
 *   model's Mach range.
 */
export function ownDragCoefficient(projectile: Projectile, mach: number, airspeed: number): number {
  return call(() => wasm.ownDragCoefficient(projectile, mach, airspeed));
}

/**
 * The air at an altitude in an atmosphere model.
 *
 * @param atmosphere - The atmosphere model.
 * @param altitude - Altitude above mean sea level, m.
 * @returns Density, speed of sound and temperature.
 * @throws {@link OutOfRangeError} outside the model's altitude range,
 *   {@link InvalidInputError} for an invalid model.
 */
export function airAt(atmosphere: Atmosphere, altitude: number): Air {
  return call(() => wasm.airAt(atmosphere, altitude));
}

/**
 * The magnitude of WGS 84 normal gravity at a point (NIMA TR8350.2, 3rd ed.
 * with Amendment 1, (4-5)–(4-15)), including the centrifugal acceleration
 * of the earth's rotation.
 *
 * @param latitude - Geodetic latitude, rad (−π/2 to π/2).
 * @param ellipsoidalHeight - Height above the WGS 84 ellipsoid, m (−1000
 *   to 100000); not the altitude above mean sea level.
 * @returns Normal gravity, m/s².
 * @throws {@link OutOfRangeError} (kind `GravityHeightOutOfRange`) outside
 *   the valid heights, {@link InvalidInputError} for a non-finite input
 *   or a latitude beyond ±π/2.
 */
export function normalGravity(latitude: number, ellipsoidalHeight: number): number {
  return call(() => wasm.normalGravity(latitude, ellipsoidalHeight));
}

/**
 * The 24 Mach numbers at which the drag estimator's source program
 * evaluates the drag coefficient (R. L. McCoy, ARBRL-TR-02293, listing
 * `DATA` statement), in increasing order. For a blunt nose some may fall
 * in the unverified band just above Mach 1 (see {@link estimateDrag}) and
 * must be left out.
 */
export const REPORT_MACH_NUMBERS: readonly number[] = Object.freeze([
  0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.925, 0.95, 0.975, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 2.0, 2.2,
  2.5, 3.0, 3.5, 4.0,
]);

/**
 * Estimates the zero-yaw drag coefficient and its components (head,
 * skin friction, rotating band, boattail, base) from projectile geometry,
 * by R. L. McCoy's MC DRAG method (BRL Technical Report ARBRL-TR-02293,
 * 1981). Each Mach number is evaluated independently.
 *
 * The method is an empirical correlation. Its stated 1σ uncertainty is
 * about 3 % at supersonic speeds, up to 11 % near Mach 0.95, and about 6 %
 * at subsonic speeds; it is stated valid for Mach 0.5 to 5 and reference
 * diameters 4 to 400 mm, though its published checks end at Mach 4 (the
 * supersonic head-drag fit covers Mach 1 to 4). It assumes zero yaw,
 * sea-level air at 15 °C for the Reynolds number, and γ = 1.4. Noses
 * blunter than a hemisphere (thickness ratio
 * τ = (1 − meplatDiameter)/noseLength above 2) are refused.
 *
 * Mach numbers in the open band from 1 to 1 + 0.37·τ^1.85, where the
 * method's head drag could not be verified against its published outputs,
 * are refused (see {@link unverifiedMachBand}). The band's upper end is
 * about 1.04 for a long secant-ogive nose (τ 0.30), 1.05 for τ 0.33, 1.07
 * for a 0.30-in match bullet (τ 0.39), 1.09 for τ 0.47, 1.26 for τ 0.83,
 * 1.49 for a round-nose pistol bullet (τ 1.17) and 2.33 for a hemisphere.
 *
 * To fly the estimate, use {@link estimatedDragTable}.
 *
 * @param geometry - The projectile geometry.
 * @param machNumbers - Mach numbers, 0.5 to 5, outside the unverified band.
 * @returns The estimate at each Mach number, any warnings, and the band.
 * @throws {@link InvalidInputError} for invalid geometry or Mach numbers,
 *   {@link OutOfRangeError} (kind `DragEstimateMachUnverified`) for a Mach
 *   number in the unverified band.
 */
export function estimateDrag(geometry: ProjectileGeometry, machNumbers: readonly number[]): DragEstimate {
  return call(() => wasm.estimateDrag(geometry, machNumbers));
}

/**
 * The open interval of Mach numbers `[min, max]`, from 1 to
 * 1 + 0.37·τ^1.85, that {@link estimateDrag} refuses for this geometry.
 *
 * @param geometry - The projectile geometry.
 * @returns `[1, upper end]`.
 * @throws {@link InvalidInputError} for invalid geometry.
 */
export function unverifiedMachBand(geometry: ProjectileGeometry): [number, number] {
  return call(() => wasm.unverifiedMachBand(geometry));
}

/**
 * A drag table of the estimated total drag coefficients at the given Mach
 * numbers (in increasing order), ready to use as a projectile's `drag`.
 * By default the points must all lie on one side of the unverified band
 * (at or below Mach 1, or at or above its upper end): a table spanning it
 * would fill it by interpolation rather than by the method and is refused.
 * Set `interpolateUnverifiedBand` to accept that.
 *
 * @param geometry - The projectile geometry.
 * @param machNumbers - Mach numbers, 0.5 to 5, increasing, outside the band.
 * @param options - Interpolation and whether to bridge the band.
 * @returns A `table` drag model.
 * @throws {@link OutOfRangeError} (kind `DragTableSpansUnverifiedBand`) if
 *   the points span the band and bridging was not asked for; the errors of
 *   {@link estimateDrag}; {@link InvalidInputError} (kind
 *   `InvalidDragTable`) for fewer than two or unordered points.
 */
export function estimatedDragTable(
  geometry: ProjectileGeometry,
  machNumbers: readonly number[],
  options?: EstimatedDragTableOptions,
): DragModel {
  return call(() => wasm.estimatedDragTable(geometry, machNumbers, options));
}

/**
 * The 17 Mach numbers at which the SPIN-73 method is defined (the Mach
 * column of the sample outputs of Picatinny Arsenal Technical Report
 * 4588), in increasing order.
 */
export const SPIN73_MACH_NUMBERS: readonly number[] = Object.freeze([
  0.01, 0.6, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.35, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 5.0,
]);

/**
 * The probable errors of the SPIN-73 damping moment coefficient, from the
 * report's Table 1 (Picatinny Arsenal TR 4588, p. 28), in the report's
 * normalisation: halve `probableError` to set it beside
 * {@link Spin73Node.pitchDamping}. The table gives a value at these four
 * Mach numbers only.
 */
export const SPIN73_PITCH_DAMPING_PROBABLE_ERRORS: readonly Spin73ProbableError[] = Object.freeze([
  Object.freeze({ mach: 0.8, probableError: 3.0, dataPoints: 78 }),
  Object.freeze({ mach: 1.05, probableError: 3.0, dataPoints: 78 }),
  Object.freeze({ mach: 1.5, probableError: 3.0, dataPoints: 63 }),
  Object.freeze({ mach: 2.0, probableError: 3.0, dataPoints: 63 }),
]);

/**
 * The probable errors of the SPIN-73 Magnus moment coefficient, from the
 * report's Table 1 (Picatinny Arsenal TR 4588, p. 28), in the report's
 * normalisation: halve `probableError` to set it beside
 * {@link Spin73Node.magnusMoment}. The table gives a value at these seven
 * Mach numbers only, none above Mach 2.5. They are as large as typical
 * values of the coefficient.
 */
export const SPIN73_MAGNUS_MOMENT_PROBABLE_ERRORS: readonly Spin73ProbableError[] = Object.freeze([
  Object.freeze({ mach: 0.8, probableError: 0.18, dataPoints: 72 }),
  Object.freeze({ mach: 0.95, probableError: 0.16, dataPoints: 72 }),
  Object.freeze({ mach: 1.1, probableError: 0.16, dataPoints: 72 }),
  Object.freeze({ mach: 1.2, probableError: 0.12, dataPoints: 59 }),
  Object.freeze({ mach: 1.5, probableError: 0.12, dataPoints: 59 }),
  Object.freeze({ mach: 2.0, probableError: 0.12, dataPoints: 59 }),
  Object.freeze({ mach: 2.5, probableError: 0.12, dataPoints: 59 }),
]);

/**
 * Estimates the spin damping, Magnus force, small-yaw Magnus moment (with
 * its centre of pressure) and pitch damping coefficients of a
 * spin-stabilised body from its proportions, at the 17 Mach numbers of
 * {@link SPIN73_MACH_NUMBERS}, by the SPIN-73 method: a partial port of the
 * program listed in R. H. Whyte, *SPIN-73, An Updated Version of the
 * SPINNER Computer Program*, Picatinny Arsenal Technical Report 4588
 * (November 1973). **Experimental**: it may change in a minor release.
 *
 * This is an empirical fit published in 1973, not a physical model, and
 * nothing in the library uses it unless you call it and pass its tables
 * on. Read before use:
 *
 * - Accuracy as the report states it (its Table 1, in its normalisation):
 *   a probable error of 3.0 for the damping moment coefficient and 0.12 to
 *   0.18 for the Magnus moment coefficient, the latter as large as typical
 *   values; none stated for the spin damping or the Magnus force, and none
 *   above Mach 2.5. See {@link SPIN73_PITCH_DAMPING_PROBABLE_ERRORS} and
 *   {@link SPIN73_MAGNUS_MOMENT_PROBABLE_ERRORS}. The report's comparison
 *   cases are thirteen projectiles of 20 mm to 175 mm, 3.8 to 10 calibres
 *   long, with noses of 1.6 to 5.5 calibres and boattails up to 1 calibre;
 *   it does not state the calibre range of its data. `warnings` marks a
 *   geometry outside those spans.
 * - Not provided, because part of the method could not be recovered from
 *   the available copy of the report: the Magnus moment and its centre of
 *   pressure for a body longer than 6 calibres (at every Mach number), and
 *   the pitch damping of a boattailed body from Mach 1.1 to 2.5. Those
 *   values are `null`. The lift force, overturning moment, yaw drag and
 *   drag of the report's program are not ported at all, so this does not
 *   make a spin-dependent trajectory runnable from geometry alone.
 * - Conventions: the report's coefficients are per pd/2V and qd/2V; the
 *   values in `nodes` are per pd/V and qd/V, half the report's
 *   (`reportRows` has the report's own numbers). For the Magnus moment and
 *   the pitch damping the factor and sign are reproduced by a check
 *   against stability results printed in the report (its Table 14). That
 *   check is conditional: the inputs of that table include five with
 *   digits that are doubtful in the available copy (total, nose and
 *   boattail lengths, diameter, axial inertia). The damping factors also
 *   depend on the air density, which the table echoes rounded to five
 *   decimals; that part of the check holds for densities inside the
 *   rounding of that echo, not at the echoed value itself. For the spin
 *   damping the factor rests on the report's printed definition, and the
 *   factor and sign are reproduced by the dynamic stability factors of
 *   the same table (the report's one sample case with mass properties),
 *   conditionally on the same doubtful input digits. For the Magnus
 *   force the factor rests on the printed definition and the sign is
 *   inferred, since the report states no sign convention.
 * - The Magnus moment is the small-yaw value: the report labels it the
 *   "zero yaw" coefficient, and the centre of pressure it is formed from
 *   the one "at 1° yaw or less". In the report's own sample outputs the
 *   value at 5° yaw can have the opposite sign.
 * - Checked against the report's sample cases with clearly legible inputs:
 *   the spin damping, and the Magnus force and pitch damping of a
 *   square-based body. Checked only conditionally on input digits that
 *   are doubtful in the available copy of the report: the Magnus moment
 *   and its centre of pressure, and the boattail terms of the Magnus
 *   force and of the pitch damping.
 *
 * Results are approximate simulations; verify them independently before
 * any real-world use.
 *
 * @param geometry - Total, nose and boattail length and centre of gravity.
 * @returns The estimate at the 17 Mach numbers, the same in the report's
 *   normalisation, warnings, and where each coefficient is provided.
 * @throws {@link InvalidInputError} for a geometry outside the method's
 *   dimension limits (total length 2.5 to 10, nose 1.2 to 5.5, boattail 0
 *   to 2 calibres; if given, meplat up to 0.35 and band 1 to 1.06
 *   calibres) or otherwise invalid.
 */
export function estimateSpin73(geometry: Spin73Geometry): Spin73Estimate {
  return call(() => wasm.estimateSpin73(geometry));
}

/**
 * A coefficient table of one SPIN-73 coefficient (see
 * {@link estimateSpin73}), ready to use as a field of a projectile's
 * `spin`: `spinDamping`, `magnusForce`, `magnusMoment` or `pitchDamping`.
 * **Experimental.**
 *
 * The table holds exactly the estimated values. **What it gives between
 * the 17 Mach numbers is this library's interpolation, not part of
 * SPIN-73**; the grid is coarse above Mach 2. It covers Mach 0.01 to 5, or
 * the grid's Mach numbers inside `machRange`, and is never extrapolated:
 * using it below its first or above its last Mach number is an
 * {@link OutOfRangeError}. A table never spans a Mach number where the
 * coefficient is not provided: for the pitch damping of a boattailed body
 * use `machRange` with one of the intervals of `availableMachRanges`
 * (`[0.01, 1.05]` or `[3, 5]`); neither table answers between Mach 1.05
 * and 3.
 *
 * @param geometry - The projectile geometry.
 * @param coefficient - The coefficient to tabulate.
 * @param options - Interpolation and an optional Mach interval.
 * @returns A coefficient table.
 * @throws {@link NotAvailableError} (kind `Spin73CoefficientWithheld`,
 *   with `coefficient`, `min`, `max` and `reason`) if the coefficient is
 *   not provided at a Mach number the table would hold;
 *   {@link InvalidInputError} for an invalid geometry or a Mach interval
 *   that holds fewer than two Mach numbers of the grid.
 */
export function spin73CoefficientTable(
  geometry: Spin73Geometry,
  coefficient: Spin73Coefficient,
  options?: Spin73TableOptions,
): CoefficientTable {
  return call(() => wasm.spin73CoefficientTable(geometry, coefficient, options));
}

/** The closed Mach interval over which {@link estimateMoore72} is offered. */
export const MOORE72_MACH_RANGE: Pair = Object.freeze([0, 1.18] as const);

/**
 * The closed Mach interval of the sample output printed in the report
 * behind {@link estimateMoore72}. Outside it no printed result checks the
 * estimator.
 */
export const MOORE72_SAMPLE_MACH_SPAN: Pair = Object.freeze([0.5, 1.05] as const);

/**
 * Estimates the zero-yaw normal-force slope, its centre of pressure and
 * the pitching and overturning moment slopes of a body from Mach 0 to
 * 1.18, from its geometry: a partial port of the empirical normal-force
 * routine (`NORMFO`) of the program listed in F. G. Moore, *Body Alone
 * Aerodynamics of Guided and Unguided Projectiles at Subsonic, Transonic
 * and Supersonic Mach Numbers*, NWL Technical Report TR-2796, U.S. Naval
 * Weapons Laboratory (November 1972). **Experimental**: it may change in a
 * minor release.
 *
 * This is an empirical fit to artillery shells, not a physical model, and
 * nothing in the library uses it unless you call it and pass its tables
 * on. Read before use:
 *
 * - Offered for one class of body only: a nose that starts at a flat
 *   meplat, one cylindrical afterbody and one conical boattail (see
 *   {@link Moore72Geometry}). A pointed nose, a rounded nose cap, a nose
 *   of several segments, a body without a boattail or without a cylinder,
 *   a flare, a boattail that is not one cone or is shallower than one
 *   degree, an afterbody longer than 8 calibres, and a rotating band or
 *   any step are refused with a {@link NotAvailableError} that names what
 *   was found. Nothing above Mach 1.18, no drag, and no coefficient that
 *   depends on spin or pitching rate.
 * - Accuracy: the report gives no error statistics for this routine; in
 *   words it claims about ninety percent or better for the force
 *   coefficients of most configurations, for artillery shells. Compared
 *   for this library with spark-range measurements of six small-arms
 *   bullets (7.62 mm and caliber .50), the estimate is rough: below Mach
 *   1.05 the lift force slope has an rms error of 14 % and the
 *   overturning moment slope 11 % (mean +6 %); from Mach 1.05 to 1.16
 *   the lift is 19 % low and the overturning moment 23 % high on average.
 *   Where measured coefficients exist, use them.
 * - Two departures from the printed listing. One table entry printed
 *   without its decimal point is used as 0.115, where the report's own
 *   sample output shows that its program ran with about zero there. For
 *   an afterbody shorter than 1.5 calibres this changes the normal-force
 *   slope between Mach 0.6 and 1.18: by at most 0.005 for an afterbody
 *   of 1 to 1.5 calibres, and by up to 0.133 for a shorter one (at 0.34
 *   calibre and Mach 0.8; 0.115 at 0.5 calibre, which is 5 % of a
 *   normal-force slope of 2.3 and 11.5 % of a slope of 1.0). And the nose volume and nose-end slope are exact instead of
 *   coming from the program's grid of body points (at most 0.0011 in the
 *   moment slope for the report's sample case).
 * - A boattail steeper than about six degrees is computed as one of five
 *   degrees whatever its angle; that is the rule of the program's listing
 *   (`"boattailAngleLimited"`).
 *
 * Results are approximate simulations; verify them independently before
 * any real-world use.
 *
 * @param geometry - The body, in one of four forms.
 * @returns The estimate at the Mach numbers of the library's grid, the
 *   body as the estimator reads it, and warnings.
 * @throws {@link NotAvailableError} (kind `Moore72GeometryWithheld`, with
 *   `feature` and `reason`) for a body outside the offered class;
 *   {@link InvalidInputError} for an invalid geometry.
 */
export function estimateMoore72(geometry: Moore72Geometry): Moore72Estimate {
  return call(() => wasm.estimateMoore72(geometry));
}

/**
 * The Moore 1972 estimate (see {@link estimateMoore72}) at one Mach number
 * from 0 to 1.18: the method evaluated there, not an interpolation.
 * **Experimental.**
 *
 * @param geometry - The body.
 * @param mach - Mach number, 0 to 1.18.
 * @throws {@link OutOfRangeError} (kind `MachOutOfRange`) outside Mach 0
 *   to 1.18; otherwise as {@link estimateMoore72}.
 */
export function moore72CoefficientsAt(geometry: Moore72Geometry, mach: number): Moore72Node {
  return call(() => wasm.moore72CoefficientsAt(geometry, mach));
}

/**
 * A coefficient table from the Moore 1972 estimate (see
 * {@link estimateMoore72}), ready to use as the `liftForce` or
 * `overturningMoment` field of a projectile's `spin`. **Experimental.**
 *
 * - `"overturningMoment"`: the slope about the centre of gravity, by exact
 *   transfer from the nose.
 * - `"liftForce"`: C_Lα = C_Nα − C_D0, exact at zero yaw. C_D0 is the
 *   projectile's own zero-yaw drag coefficient, taken from
 *   `options.projectile` as its trajectory takes it: the drag model's
 *   coefficient times m/(C d²), with the ballistic coefficient C and the
 *   mass and diameter of the projectile's `spin`. For a standard drag
 *   function (G1, G7) that is the function times the projectile's form
 *   factor, not the function itself, which is why a drag model alone is
 *   not accepted. The drag coefficient is 10 to 30 % of the normal-force
 *   slope, so the table depends on the drag description to that extent,
 *   and belongs to the projectile it was made with
 *   ({@link ownDragCoefficient} gives that drag coefficient). A
 *   velocity-banded ballistic coefficient needs `options.speedOfSound`
 *   and gives a table that is exact for that speed of sound only.
 *
 * The overturning moment table covers Mach 0 to 1.18. The lift force
 * table covers the part of Mach 0 to 1.18 that the drag model covers: it
 * starts at the drag model's lowest Mach number when that is above 0 (G1
 * starts near Mach 0.03). The first and last of `points` give the range.
 * A trajectory fails anyway where its Mach number leaves the drag
 * model's range, so nothing is lost. No table is extrapolated: using one
 * above Mach 1.18 is an {@link OutOfRangeError}. A trajectory that starts
 * faster needs a table from another source above Mach 1.18; join the
 * points of both into one table.
 *
 * Between its Mach numbers a table gives this library's interpolation.
 * For the overturning moment, and for the normal-force part of the lift,
 * that stays within 0.00003 of the method in the normal-force slope and
 * within 0.0003 in the overturning moment slope for the bodies measured
 * (more for a body longer than 15 calibres with its centre of gravity at
 * one end).
 *
 * The lift force table also holds the Mach numbers at which the drag
 * model changes piece (the points of a `"table"` drag model and of the
 * standard drag functions, the zone limits of `"ingalls"` and
 * `"smallSphere"`). At every Mach number of the table its value is
 * exactly the normal-force slope less {@link ownDragCoefficient}; between
 * them the equality holds to these measured figures for a 7.62 mm bullet
 * body: a linearly interpolated drag table in a `"linear"` lift table is
 * reproduced exactly (the 0.00003 above remains); G7 at a form factor of
 * 1.195 differs by at most 0.00006 with `"linear"` and 0.000015 with
 * `"monotoneCubic"`, G1 by 0.000015 and 0.00001; a linearly interpolated
 * drag table in a `"monotoneCubic"` lift table has its corners rounded,
 * by 0.0002 for a curve with a sharp transonic rise, so use `"linear"`
 * for the lift table of a linearly interpolated drag curve.
 *
 * The rounding of corners by a `"monotoneCubic"` lift table grows with
 * the corner and has no bound (0.009 for a ramp of 0.1 in the drag
 * coefficient over a millionth of a Mach number); a `"linear"` lift table
 * reproduces the same drag to rounding. What the table guarantees is its
 * values at its own Mach numbers.
 *
 * **The default interpolation throws for some projectiles.** Where the
 * projectile's drag steps inside the table (at a velocity band bound
 * between different ballistic coefficients, or at a zone limit of the
 * `"ingalls"` or `"smallSphere"` drag model) the lift steps with it, the
 * table holds both sides, and only `interpolation: "linear"` is accepted:
 * the default `"monotoneCubic"` would bend the table beside the step and
 * is refused with an {@link InvalidInputError} of kind
 * `Moore72LiftForceStep`. Two rules decide the details: drag
 * coefficients at two neighbouring floating-point Mach numbers that
 * differ by more than rounding (64 units in the last place) are a step,
 * and a table that is not `"linear"` leaves out a Mach number closer than
 * 1.5e-11 to the one before it. The Rust API documentation of
 * `Moore72Estimate::lift_force_table` gives the figures.
 *
 * @param geometry - The body.
 * @param coefficient - The coefficient to tabulate.
 * @param options - The projectile and speed of sound (for the lift
 *   force) and the interpolation.
 * @throws {@link InvalidInputError} for `"liftForce"` without
 *   `options.projectile`, without `spin` in it, with a `spin` of another
 *   diameter than the geometry, with velocity bands and no
 *   `options.speedOfSound` (kind `Moore72SpeedOfSoundMissing`), or with a
 *   step of the drag inside the table and an interpolation other than
 *   `"linear"` (kind `Moore72LiftForceStep`); {@link OutOfRangeError} if the drag model
 *   covers no part of Mach 0 to 1.18; otherwise as
 *   {@link estimateMoore72}.
 */
export function moore72CoefficientTable(
  geometry: Moore72Geometry,
  coefficient: Moore72Coefficient,
  options?: Moore72TableOptions,
): CoefficientTable {
  return call(() => wasm.moore72CoefficientTable(geometry, coefficient, options));
}

/**
 * The mass, centre of gravity and axial and transverse moments of inertia
 * of an axisymmetric body made of uniform-density regions, computed from
 * its shape: the values a spin description needs (`mass`,
 * `axialMomentOfInertia`, `transverseMomentOfInertia`).
 *
 * The integrals are exact for the profiles given (straight segments by
 * closed formulas, circular arcs by Gauss–Legendre quadrature converged to
 * the rounding of a double), so the result is as good as the shape and the
 * densities: a homogeneous body is only an approximation of a jacketed
 * bullet. To use a weighed mass, multiply `mass` and both moments of
 * inertia by weighed mass / `mass`; that is exact when the ratios between
 * the densities of the parts are right.
 *
 * @param body - The outer profile and density, with any inserts and
 *   cavities as one ordered list of regions (lengths in m, densities in
 *   kg/m³; a region without a density is a cavity).
 * @returns The mass properties, in SI units.
 * @throws {@link InvalidInputError}: kind `InvalidParameter` for an
 *   invalid profile or density or a body whose cavities leave no material;
 *   kind `RegionNotNested` (with `axialPosition`, m, and `reason`) for an
 *   insert or cavity that is not inside the body.
 */
export function massProperties(body: Body): MassProperties {
  return call(() => wasm.massProperties(body));
}

/**
 * The profile of the body a drag-estimator geometry describes, with x = 0
 * at the nose tip: the nose (a cone for headshape 0, otherwise the single
 * convex arc with that headshape through the meplat edge and the nose's
 * junction with the cylinder), the cylinder, and the boattail or flare.
 * The rotating band is not part of the profile.
 *
 * @param geometry - The projectile geometry.
 * @returns The profile, with lengths in metres; arcs are returned as
 *   `"arc"` segments.
 * @throws {@link InvalidInputError} (kind `InvalidParameter`) for invalid
 *   geometry, a geometry with a rotating band (`bandDiameter` other than
 *   1), or a headshape that no single-valued arc of that nose length and
 *   meplat can have.
 */
export function profileFromGeometry(geometry: ProjectileGeometry): Profile {
  return call(() => wasm.profileFromGeometry(geometry));
}

/**
 * The radius of a profile at the axial coordinate `x`. Use it to make one
 * part follow another: a polymer tip whose surface is the jacket's ogive
 * ends at `radiusAt(jacket, x)`.
 *
 * At a step (two profile points with the same `x`) this is the radius on
 * the base side of the step; {@link radiusAheadOf} gives the nose side.
 *
 * @param profile - The profile (lengths in m).
 * @param x - Axial coordinate, m.
 * @returns The radius, m, or `undefined` if `x` is outside the profile.
 * @throws {@link InvalidInputError} for an invalid profile.
 */
export function radiusAt(profile: Profile, x: number): number | undefined {
  return call(() => wasm.radiusAt(profile, x));
}

/**
 * The radius of a profile at the axial coordinate `x` as seen from the
 * nose side: at a step, the radius on the nose side of the step, where
 * {@link radiusAt} gives the base side. Away from a step the two are equal.
 *
 * @param profile - The profile (lengths in m).
 * @param x - Axial coordinate, m.
 * @returns The radius, m, or `undefined` if `x` is outside the profile.
 * @throws {@link InvalidInputError} for an invalid profile.
 */
export function radiusAheadOf(profile: Profile, x: number): number | undefined {
  return call(() => wasm.radiusAheadOf(profile, x));
}

/**
 * The muzzle velocity at a propellant temperature, from a user-supplied
 * relation.
 *
 * @param relation - The relation.
 * @param temperature - Propellant temperature, K.
 * @returns Muzzle velocity, m/s.
 * @throws {@link OutOfRangeError} outside a table's temperatures,
 *   {@link InvalidInputError} for invalid input.
 */
export function muzzleVelocityAt(relation: MuzzleVelocityRelation, temperature: number): number {
  return call(() => wasm.muzzleVelocityAt(relation, temperature));
}

/**
 * The linearized pitching and yawing motion (R. L. McCoy, *Modern Exterior
 * Ballistics*, Ch. 10) of a projectile in a given state: gyroscopic and
 * dynamic stability factors S_g = P²/(4M) (10.85) and S_d = 2T/H (10.107),
 * and the epicyclic modes, exact (10.96)/(10.97) and in the book's
 * first-order form (10.102)–(10.105). A result of the linear theory:
 * small yaw and coefficients constant near the state.
 *
 * @param spin - The projectile's spin properties (the coefficient tables
 *   are not used here).
 * @param coefficients - The aerodynamic coefficients at the current Mach
 *   number.
 * @param density - Air density, kg/m³.
 * @param airspeed - Speed relative to the air, m/s.
 * @param spinRate - Spin rate, rad/s (positive for right-hand spin).
 * @returns The stability quantities.
 * @throws {@link InvalidInputError} for invalid input or a zero
 *   overturning moment or damping term.
 */
export function linearStability(
  spin: SpinProperties,
  coefficients: AerodynamicCoefficients,
  density: number,
  airspeed: number,
  spinRate: number,
): LinearStability {
  return call(() => wasm.linearStability(spin, coefficients, density, airspeed, spinRate));
}

/**
 * {@link linearStability} for dimensionless inputs, such as the rounded
 * values printed in a worked example.
 *
 * @param parameters - ρSd/2m, m d²/I_x, m d²/I_y, p d/V and the coefficients.
 * @returns The stability quantities.
 * @throws {@link InvalidInputError} for invalid input.
 */
export function linearStabilityFromParameters(parameters: StabilityParameters): LinearStability {
  return call(() => wasm.linearStabilityFromParameters(parameters));
}

/**
 * The aerodynamic jump due to the wind across the bore at the muzzle,
 * from the linear theory of McCoy, Ch. 12, §12.9:
 * J_A = i k_x² (C_Lα/C_Mα)(2π/n) ξ₀ with ξ₀ = (W_up + i W_z)/V₀ ((12.93),
 * (12.98)); for a right-hand twist a wind from the left throws the bullet
 * down. The lag drift of the crosswind is part of the trajectory itself.
 *
 * @param spin - Spin properties with `liftForce` and `overturningMoment`.
 * @param conditions - Muzzle velocity, Mach number, density and wind.
 * @returns The jump angles, rad.
 * @throws {@link InvalidInputError} if data are missing or invalid,
 *   {@link OutOfRangeError} if the Mach number is outside a table or the
 *   projectile is gyroscopically unstable at the muzzle.
 */
export function aerodynamicJump(spin: SpinProperties, conditions: MuzzleConditions): AerodynamicJump {
  return call(() => wasm.aerodynamicJump(spin, conditions));
}

/**
 * The muzzle velocity at which the constant of Miller's stability rule
 * holds, m/s: 2800 ft/s (D. Miller, *Precision Shooting*, March 2005).
 */
export const MILLER_REFERENCE_MUZZLE_VELOCITY: number = fromFeetPerSecond(2800);

/**
 * The air density at which the constant of Miller's stability rule holds,
 * kg/m³: 0.075126 lb/ft³, the Army Standard Metro atmosphere at sea level
 * (D. Miller, *Precision Shooting*, March 2005).
 */
export const MILLER_REFERENCE_AIR_DENSITY: number = fromPoundsPerCubicFoot(0.075126);

/**
 * Estimates the gyroscopic stability factor at the muzzle by Don Miller's
 * empirical twist rule, from the bullet's mass, diameter and length and
 * the rifling twist. **Experimental**: it may change in a minor release.
 *
 * With the mass m in grains, the diameter d in inches, and the length l
 * and the twist t in calibres,
 * s = 30 m / (t² d³ l (1 + l²)) · (v / 2800 ft/s)^(1/3) · ρ_std / ρ
 * (D. Miller, "A New Rule for Estimating Rifling Twist", *Precision
 * Shooting*, March 2005, pp. 43–48; "How Good Are Simple Rules For
 * Estimating Rifling Twist", *Precision Shooting*, June 2009, pp. 48–52).
 * With `metalLength`, the factor (1 + l²) uses the length of the metal
 * part: the form for plastic-tipped bullets of M. W. Courtney and D. G.
 * Miller, "A Stability Formula for Plastic-Tipped Bullets"
 * (arXiv:1410.5340, arXiv:1410.5737). Inputs here are in SI units.
 *
 * This is an empirical fit, not a physical model, and nothing else in the
 * library calls it. Where a projectile has `spin` with an overturning
 * moment table, the stability factor reported along its trajectory (or by
 * {@link linearStability}) is the physical result and the one to use.
 *
 * Stated accuracy: over 40 measured cases of 14 bullets the estimated
 * twist has a standard deviation of 2.8 % from the actual one, 95 % of
 * the cases within 5.2 %; the percentage error of a stability factor is
 * about double. The cases span lengths of 3.14 to 5.48 calibres and
 * velocities of 1120 to 3696 ft/s; outside them the estimate is still
 * returned, with a flag. The rule is for solid and solid-core bullets and
 * gives the value at the muzzle only. Its author reports anecdotal
 * evidence that plastic-tipped and hollow-base bullets may have larger
 * errors. The original form underestimates the stability of
 * plastic-tipped and open-tip match bullets, and both forms that of
 * bullets with a core much less dense than the jacket; the plastic-tip
 * form was tested on three bullets, two of them by tumbling alone. The
 * velocity correction is, in its author's words, very crude; below
 * 1120 ft/s the value for 1120 ft/s is used, and above 3600 ft/s it may,
 * by the same anecdotal evidence, call for a faster twist than needed.
 * Courtney and Miller print the air
 * correction with a reference pressure of 29.92 in Hg where Miller's is
 * 750 mm Hg, a difference of 1.33 %; Miller's reference is used for both
 * forms.
 *
 * @param rule - The bullet, the twist and optionally the metal length,
 *   the muzzle velocity and the air density.
 * @returns The estimate and its flags.
 * @throws {@link InvalidInputError} if a value is not finite and positive,
 *   or the metal length exceeds the length.
 */
export function millerStabilityFactor(rule: MillerStability): MillerEstimate {
  return call(() => wasm.millerStabilityFactor(rule));
}

/**
 * Estimates, by Miller's empirical twist rule, the rifling twist that
 * gives a bullet a chosen gyroscopic stability factor at the muzzle, at
 * the rule's muzzle velocity and air density. **Experimental.** See
 * {@link millerStabilityFactor} for the formula, its sources, its stated
 * accuracy and its limits. The twist given in `rule` enters only through
 * its direction, which the result keeps.
 *
 * @param rule - The bullet, a twist and optionally the metal length, the
 *   muzzle velocity and the air density.
 * @param stabilityFactor - The stability factor wanted: finite and
 *   positive.
 * @returns The estimated twist and its flags.
 * @throws {@link InvalidInputError} if a value is not finite and positive,
 *   or the metal length exceeds the length.
 */
export function millerTwistFor(rule: MillerStability, stabilityFactor: number): MillerTwistEstimate {
  return call(() => wasm.millerTwistFor(rule, stabilityFactor));
}

/**
 * Trues a shot: fits the muzzle velocity, a ballistic-coefficient scale
 * factor and drag corrections at Mach knots to observed heights, windages,
 * velocities and times of flight, by weighted nonlinear least squares
 * (Levenberg–Marquardt) with full trajectories of each shot's own model.
 * Reports standard errors, the correlation matrix and confidence
 * intervals (linearised). Experimental.
 *
 * It can also fit one correction of the ratio of the lift force to the
 * overturning moment coefficient of a spinning projectile to observed
 * windages (`liftMomentCorrection`), with a shared windage zero offset
 * and a crosswind of stated uncertainty for each configuration. Windage
 * determines that one combination and nothing finer, and determines it
 * weakly: see {@link LiftMomentCorrection} and
 * {@link expectedTruingPrecision}. Such a fit is refused, with kind
 * `ParametersNotIdentifiable`, when the windages cannot separate the
 * correction from the zero offset (windages at one distance), when the
 * confidence interval of the correction reaches a coefficient of zero,
 * when the best-fitting correction is at or beyond a coefficient of zero
 * (least squares asks for a drift of the sign opposite to the model's or
 * for none: mirrored windages, for which the message names the hand of
 * the twist and the sign of windage, positive to the right, or windages
 * whose uncertainty is comparable to the drift itself), and when a
 * correction of the overturning moment makes the projectile
 * gyroscopically unstable at the step that stops the fit while it is
 * stable there without the correction (the message adds that the lift
 * force coefficient, on which `liftForceScale` acts, does not enter the
 * gyroscopic stability factor,
 * which is not a statement that a fit with it succeeds: when other
 * parameters are fitted too it can meet the stability limit through
 * them; a projectile that is unstable without the correction as well is
 * reported as `GyroscopicallyUnstable` instead). A shift of the centre
 * of gravity that is stopped, itself or at an end of its confidence
 * interval (`interval`), by a value of the overturning moment table at
 * a Mach number outside those, at the muzzle and at the observation
 * distances, of the shots that use that table is refused with kind `CorrectionLimitedByTable`,
 * which gives that Mach number. The cant, the twist, the moments of inertia, the spin
 * damping and the Magnus coefficients are taken as given.
 *
 * The result is plain numbers and carries no record of where the
 * coefficient tables of the projectiles come from: see
 * {@link coefficientOrigins}, for each configuration's shot.
 *
 * @param configurations - The shots and their observations; the parameters
 *   are shared.
 * @param settings - Which parameters to fit and how.
 * @returns The fit.
 * @throws {@link InvalidInputError} for invalid input or when the
 *   observations cannot determine the parameters (kind
 *   `ParametersNotIdentifiable`: too few observations, a parameter with no
 *   effect, parameters the data cannot tell apart, or a correction whose
 *   interval reaches a coefficient of zero; or kind
 *   `CorrectionLimitedByTable`),
 *   {@link ConvergenceError} if the fit does not converge, and any error of
 *   {@link trajectory}.
 */
export function fitTruing(
  configurations: readonly TruingConfiguration[],
  settings: TruingSettings,
): TruingResult {
  return call(() => wasm.fitTruing(configurations, settings));
}

/**
 * The standard errors that the observations of the configurations would
 * give the parameters of the settings, computed before any observation is
 * used: the values of the observations are ignored, only their kinds,
 * distances and uncertainties count. It is the fit of observations that
 * equal the predictions of the shots as given. Experimental.
 *
 * Use it to see whether a planned set of observations can determine a
 * correction at all. Windages determine the spin drift weakly: the whole
 * drift of a rifle bullet at several hundred metres is of the size of the
 * deflection by a crosswind of a few tenths of a metre per second.
 *
 * @param configurations - The shots and their observations.
 * @param settings - Which parameters would be fitted and how.
 * @returns The standard errors and correlations.
 * @throws As {@link fitTruing}, except that nothing is refused for an
 *   interval reaching a coefficient of zero.
 */
export function expectedTruingPrecision(
  configurations: readonly TruingConfiguration[],
  settings: TruingSettings,
): ExpectedPrecision {
  return call(() => wasm.expectedTruingPrecision(configurations, settings));
}

/** The fitted correction of a result and its estimate. */
function fittedCorrection(result: TruingResult): { correction: LiftMomentCorrection; estimate: Estimate } {
  const correction = result.liftMomentCorrection;
  const index = result.parameters.findIndex(
    (p) => p.kind === "liftForceScale" || p.kind === "overturningMomentScale" || p.kind === "centerOfGravityShift",
  );
  const estimate = result.estimates[index];
  if (correction === undefined || estimate === undefined) {
    throw new InvalidInputError(
      { kind: "InvalidInput" },
      "invalid input: the result is not that of a fit with a correction of the lift-to-moment ratio (liftMomentCorrection)",
    );
  }
  return { correction, estimate };
}

/**
 * `spin` with the fitted correction of the lift-to-moment ratio of
 * `result` applied to the table that carries it. Experimental.
 *
 * The corrected table is the one with which the fit computed its last
 * trajectories. For a scale factor it has the points and the
 * interpolation of the carrier's table with every value multiplied by the
 * factor (one multiplication each); for a shift of the centre of gravity it is C_Mα + Δ C_Nα on the
 * Mach interval that the two tables have in common. It keeps its
 * `origin`: a borrowed table is still borrowed and an estimated one still
 * estimated. It is marked `fitted: true` in addition, and the results
 * computed with it list the coefficient under `fitted`
 * ({@link CoefficientOrigins}). Every other property of `spin` is
 * returned as it is.
 *
 * The fit has determined one factor on the ratio of the two coefficients;
 * that it is this table which was in error is your attribution
 * ({@link LiftMomentCorrection}).
 *
 * @param spin - The spin properties of the projectile that was fitted.
 * @param result - The result of {@link fitTruing} with a
 *   `liftMomentCorrection`.
 * @returns The corrected spin properties.
 * @throws {@link InvalidInputError} if no correction was fitted, if `spin`
 *   lacks the carrier's table, or if the estimate of `result` is outside
 *   the domain of the correction (a scale factor that is not finite and
 *   positive, a shift that takes the overturning moment to zero or
 *   through it; the result of a fit never is, a result that was stored
 *   and altered may be), and any error of building the corrected table.
 */
export function correctedSpinProperties(spin: SpinProperties, result: TruingResult): SpinProperties {
  const { correction, estimate } = fittedCorrection(result);
  const corrected = call(() => wasm.correctedCoefficientTable(spin, correction, estimate.value)) as {
    readonly coefficient: "liftForce" | "overturningMoment";
    readonly table: CoefficientTable;
  };
  return { ...spin, [corrected.coefficient]: corrected.table };
}

/**
 * The uncertainty of the corrected table that the fit reports, as terms
 * for an {@link UncertaintyAnalysis} (`coefficientUncertainties`), to be
 * used with the table of {@link correctedSpinProperties}. Experimental.
 *
 * It is one term on the carrier's table, fully correlated across Mach
 * number, with a normal deviate: for a scale factor k with standard error
 * SE a relative term of SE/k; for a shift of the centre of gravity the
 * term of {@link shiftUncertainty} for the correction's normal force
 * table.
 *
 * It is the uncertainty of the **ratio** of the two coefficients as the
 * observations determine it, placed on the table that carries the
 * correction. It takes the place of a term you had on that table for how
 * well the table as a whole fits the projectile; terms for the scatter of
 * the table from one Mach number to the next stay. An error common to
 * both tables does not move the drift and is untouched by the fit: where
 * a quantity depends on one table alone, add a term shared by both. The
 * correlations with the other fitted parameters are not in it. The
 * standard error is that of the linearised fit, conditional on everything
 * that was not fitted.
 *
 * @param result - The result of {@link fitTruing} with a
 *   `liftMomentCorrection`.
 * @returns The terms (one).
 * @throws {@link InvalidInputError} if no correction was fitted.
 */
export function truedCoefficientUncertainties(result: TruingResult): CoefficientTerm[] {
  const { correction, estimate } = fittedCorrection(result);
  return call(() => wasm.truedCoefficientUncertainties(correction, estimate.value, estimate.standardError));
}

/**
 * Fits the muzzle velocity and the ballistic-coefficient scale factor to
 * two speeds measured on one flight (`near.distance` may be 0: the muzzle).
 * The fit is exact; the intervals come from `uncertainty`. Experimental.
 *
 * @param shot - The shot (drag model, nominal ballistic coefficient,
 *   conditions).
 * @param near - The nearer measurement.
 * @param far - The farther measurement.
 * @param uncertainty - Standard uncertainty of each speed, m/s.
 * @returns The fit; multiply the shot's ballistic coefficient by the
 *   scale factor's estimate.
 * @throws As {@link fitTruing}.
 */
export function ballisticCoefficientFromVelocities(
  shot: Shot,
  near: VelocityAt,
  far: VelocityAt,
  uncertainty: number,
): TruingResult {
  return call(() => wasm.ballisticCoefficientFromVelocities(shot, near, far, uncertainty));
}

/**
 * Monte Carlo analysis: `samples` full trajectories with the uncertain
 * inputs drawn from their distributions, giving the impacts in the target
 * plane, their mean, covariance and percentiles, and the hit probability
 * with Clopper–Pearson and Wilson intervals. Random numbers come from the
 * ChaCha20 generator seeded with `seed`, so a seed always gives the same
 * results (and the same as the Rust library with that generator).
 * Experimental.
 *
 * With `coefficientUncertainties` the aerodynamic coefficient tables of
 * the shot's spin description are sampled too, and with `failedSamples:
 * "count"` samples whose trajectory fails are counted instead of ending
 * the run (see {@link UncertaintyAnalysis} and {@link MonteCarloResult}).
 *
 * @param analysis - The shot, target and uncertain inputs.
 * @param samples - Number of samples (at least 2).
 * @param seed - An integer from 0 to 2^53 − 1.
 * @param percentiles - Quantiles to report, each from 0 to 1.
 * @returns The result.
 * @throws {@link InvalidInputError} for invalid input (including a
 *   coefficient term that is invalid, names a table the spin description
 *   does not have, or has knots that do not span the table's Mach
 *   numbers), and any error of {@link trajectory} for a sample, unless
 *   failed samples are counted.
 */
export function monteCarlo(
  analysis: UncertaintyAnalysis,
  samples: number,
  seed: number,
  percentiles: readonly number[] = [],
): MonteCarloResult {
  return call(() => wasm.monteCarlo(analysis, samples, seed, percentiles));
}

/**
 * The derivatives of the impact height and windage with respect to each
 * uncertain input, at the inputs' means, by central differences with a
 * step of 1e-3 standard deviations, reported as the change of the impact
 * per standard deviation (m), with elasticities and an indication of the
 * error of each difference. After the inputs come the random deviates of
 * the coefficient terms, one row each (one per knot for an
 * `"independent"` term). Experimental.
 *
 * The result is plain numbers and carries no record of where the
 * projectile's coefficient tables come from: call
 * {@link coefficientOrigins} with `analysis.shot`.
 *
 * @param analysis - The shot, target and uncertain inputs.
 * @returns One sensitivity per uncertain input and per deviate of a
 *   coefficient term.
 * @throws As {@link monteCarlo}.
 */
export function sensitivities(analysis: UncertaintyAnalysis): Sensitivity[] {
  return call(() => wasm.sensitivities(analysis));
}

/**
 * The linearised error budget: each input's contribution (∂y/∂x)² σ² to
 * the variance of the impact height and windage, largest first.
 * Experimental.
 *
 * @param analysis - The shot, target and uncertain inputs.
 * @returns The budget.
 * @throws As {@link monteCarlo}.
 */
export function errorBudget(analysis: UncertaintyAnalysis): ErrorBudget {
  return call(() => wasm.errorBudget(analysis));
}

/**
 * The impact with every uncertain input at its mean. Experimental.
 *
 * The result is plain numbers and carries no record of where the
 * projectile's coefficient tables come from: call
 * {@link coefficientOrigins} with `analysis.shot`.
 *
 * @param analysis - The shot, target and uncertain inputs.
 * @returns The impact, m.
 * @throws As {@link monteCarlo}.
 */
export function nominalImpact(analysis: UncertaintyAnalysis): Impact {
  return call(() => wasm.nominalImpact(analysis));
}

/**
 * The projectiles with reference data: published spark-range measurements
 * from three reports of the US Army Ballistic Research Laboratory (see
 * {@link ReferenceProjectileId}).
 *
 * @returns One entry per projectile, with its identifier, the name its
 *   report prints and what is held for it.
 */
export function referenceProjectiles(): ReferenceProjectile[] {
  return call(() => wasm.referenceProjectiles());
}

/**
 * Everything held for one reference projectile: the report, the measured
 * physical characteristics (SI units), every round of the report's tables
 * as printed, notes on damaged digits and printed oddities, and the
 * measured nodes of the overturning moment coefficient C_Mα and of the
 * lift force coefficient C_Lα.
 *
 * A cell of a round has a `status`: `printed` (with its `value` and the
 * number of `decimals` printed), `notGiven` or `illegible` (both with a
 * `value` of `null`; nothing is filled in). Quantities a report does not
 * give are `null`.
 *
 * A node is one round or the mean of repeat shots and says how many
 * rounds it holds, which ones, their lowest and highest values, the
 * largest yaw among them, and how their yaw was treated
 * ({@link ReferenceYawReduction}). Two numbers in the forming of nodes
 * are choices of this library, not of the reports: the gap of 0.05 in
 * Mach number that joins neighbouring rounds (`repeatShotMachWidth`) and
 * the limit of 6 degrees of yaw for the caliber .50 rounds. These are
 * measurements, with round-to-round scatter, at the Mach numbers that
 * were fired; nothing is fitted, smoothed or estimated.
 *
 * @param id - The projectile's identifier.
 * @returns The data.
 * @throws {@link InvalidInputError} (kind `InvalidInput`) for an unknown
 *   identifier.
 */
export function referenceData(id: ReferenceProjectileId): ReferenceData {
  return call(() => wasm.referenceData(id));
}

/**
 * The spin properties of a reference projectile for a twist: the measured
 * mass, reference diameter and moments of inertia, with the
 * `overturningMoment` and `liftForce` tables of measured nodes (linear
 * interpolation, never extrapolated beyond the tested Mach numbers).
 *
 * The result gives the gyroscopic stability factor
 * ({@link linearStability}) and the aerodynamic jump
 * ({@link aerodynamicJump}) within the tables. No trajectory model runs
 * on it alone: the reports contain no spin damping coefficient, no Magnus
 * force and no pitch damping force, and no drag model is offered. Add
 * your own, from another source, by spreading the result into a spin
 * description: for the modified point-mass model with the classical yaw
 * of repose a drag model and `spinDamping`; for `bradley` also
 * `magnusForce`; for `lieskeReiter` also `magnusForce` and
 * `magnusMoment`; for the six-degree-of-freedom model every table it
 * requires. A flight that leaves the Mach numbers of the tables stops
 * with an {@link OutOfRangeError}.
 *
 * The two tables carry no `origin`: they are this projectile's own
 * measurements, and results computed with them list nothing as borrowed.
 * Using them for a different projectile is borrowing, which this function
 * does not mark: use {@link borrowCoefficients}, whose tables are marked,
 * or set `origin: { kind: "borrowed", reference }` on the tables yourself.
 *
 * @param id - The projectile's identifier.
 * @param twist - The rifling twist.
 * @returns The spin properties, in SI units.
 * @throws {@link InvalidInputError}: kind `InvalidInput` for an unknown
 *   identifier, kind `InvalidParameter` for an invalid twist.
 * @throws {@link NotAvailableError} (kind `ReferenceDataNotAvailable`)
 *   for a projectile whose report gives no coefficient tables
 *   (`apitM20LiveTracer`).
 */
export function referenceSpinProperties(id: ReferenceProjectileId, twist: Twist): ReferenceSpinProperties {
  return call(() => wasm.referenceSpinProperties(id, twist));
}

/**
 * The standard deviation of a normal distribution from its probable
 * error r, the half-width of the central interval that holds half of the
 * probability: σ = r / 0.6745, the divisor being the upper quartile of the
 * standard normal distribution. It holds for a normal distribution only:
 * applying it to a quoted probable error assumes normality and that the
 * source uses the term in this sense.
 *
 * @param probableError - The probable error: finite and not negative.
 * @returns The standard deviation, in the unit of the argument.
 * @throws {@link InvalidInputError} for an invalid argument.
 */
export function standardDeviationFromProbableError(probableError: number): number {
  return call(() => wasm.standardDeviationFromProbableError(probableError));
}

/**
 * The SPIN-73 report's probable errors of the pitch damping coefficient
 * (`pitchDampingProbableErrors` of {@link estimateSpin73}) as an
 * uncertainty of a pitch damping table, for `coefficientUncertainties`:
 * absolute, with a normal deviate, with knots at the report's Mach
 * numbers 0.8, 1.05, 1.5 and 2.0. Experimental.
 *
 * The report prints the probable errors and does not define the term.
 * This library assumes: that a probable error is the deviation exceeded
 * with probability one half and the error is normal (hence the division
 * by 0.6745, {@link standardDeviationFromProbableError}); that a statistic
 * of the report's fit to its data (63 to 78 data points, by its Table 1;
 * the report does not state the calibres of those data, and its sample
 * cases are projectiles of 20 mm to 175 mm) applies to the projectile at
 * hand; and linear interpolation between the report's Mach numbers. The
 * correlation across Mach number is a required argument because the
 * report says nothing about it.
 *
 * The result is defined from Mach 0.8 to 2.0 only: an analysis refuses it
 * for a table with a node outside that range. Restrict the table
 * (`machRange` of {@link spin73CoefficientTable}) or add knots with
 * figures of your own to the `profile`. The report states no probable
 * error for the spin damping or the Magnus force.
 *
 * @param acrossMach - `"full"`: the estimate is too high or too low at
 *   every Mach number together; `"independent"`: each of the report's
 *   Mach numbers has its own error.
 * @returns The uncertainty, in this library's normalisation of the
 *   coefficient.
 * @throws {@link InvalidInputError} for an invalid argument.
 */
export function spin73PitchDampingUncertainty(acrossMach: "full" | "independent"): CoefficientUncertainty {
  return call(() => wasm.spin73PitchDampingUncertainty(acrossMach));
}

/**
 * The SPIN-73 report's probable errors of the Magnus moment coefficient
 * as an uncertainty of a Magnus moment table: as
 * {@link spin73PitchDampingUncertainty}, with the same assumptions, with
 * knots at Mach 0.8, 0.95, 1.1, 1.2, 1.5, 2.0 and 2.5, and defined from
 * Mach 0.8 to 2.5 only. Experimental.
 *
 * @param acrossMach - The correlation across Mach number.
 * @returns The uncertainty, in this library's normalisation of the
 *   coefficient.
 * @throws {@link InvalidInputError} for an invalid argument.
 */
export function spin73MagnusMomentUncertainty(acrossMach: "full" | "independent"): CoefficientUncertainty {
  return call(() => wasm.spin73MagnusMomentUncertainty(acrossMach));
}

/**
 * The scatter of repeat shots of a coefficient of a reference projectile:
 * the pooled standard deviation of the rounds about the means of their
 * nodes, over the nodes of at least two rounds, with its degrees of
 * freedom ν. Experimental.
 *
 * It is a statistic of very few rounds (ν from 1 to 10) and is applied to
 * nothing by this library. It assumes the same absolute scatter at every
 * node; it contains the variation of the coefficient across the Mach
 * numbers of a node and between the yaw levels of its rounds, not only
 * measurement error; and it is itself uncertain: for normal scatter the
 * 95 % interval of the true standard deviation divided by this one is
 * 0.45 to 31.9 for ν = 1, 0.57 to 3.7 for ν = 3 and 0.70 to 1.75 for
 * ν = 10.
 *
 * @param id - The projectile's identifier.
 * @param coefficient - `"overturningMoment"` or `"liftForce"`.
 * @returns The pooled standard deviation with its degrees of freedom.
 * @throws {@link InvalidInputError} for an unknown identifier or another
 *   coefficient; {@link NotAvailableError} (kind
 *   `ReferenceDataNotAvailable`) where no node has two rounds.
 */
export function referenceRepeatShotScatter(
  id: ReferenceProjectileId,
  coefficient: CoefficientName,
): RepeatShotScatter {
  return call(() => wasm.referenceRepeatShotScatter(id, coefficient));
}

/**
 * The scatter of the nodes of a coefficient of a reference projectile as
 * an uncertainty of its table ({@link referenceSpinProperties}), from a
 * standard deviation of a single round that the caller gives: absolute,
 * normal, independent from node to node, with one knot at each node's
 * Mach number and the standard deviation `roundStandardDeviation`/√n for
 * a node of n rounds. Experimental.
 *
 * There is no default for the number: it can be the pooled
 * {@link referenceRepeatShotScatter} (with its few degrees of freedom in
 * mind) or the caller's own. It covers the random part only: a systematic
 * error common to all nodes, the one-sided yaw bias of the caliber .50
 * nodes and the error of the straight line between nodes are not in it.
 *
 * @param id - The projectile's identifier.
 * @param coefficient - `"overturningMoment"` or `"liftForce"`.
 * @param roundStandardDeviation - The standard deviation of one round, in
 *   the coefficient's units: finite and positive.
 * @returns The uncertainty.
 * @throws {@link InvalidInputError} for invalid input;
 *   {@link NotAvailableError} where the coefficient has no table.
 */
export function referenceNodeScatterUncertainty(
  id: ReferenceProjectileId,
  coefficient: CoefficientName,
  roundStandardDeviation: number,
): CoefficientUncertainty {
  return call(() => wasm.referenceNodeScatterUncertainty(id, coefficient, roundStandardDeviation));
}

/**
 * The coefficients of a shot's projectile whose table is borrowed from
 * another projectile and those whose table is an estimate of this
 * library. Experimental.
 *
 * Every {@link TrajectoryPoint}, {@link MonteCarloResult} and
 * {@link ErrorBudget} carries this record as `coefficientOrigins`. No
 * other result does: for {@link zero}, {@link zeroRanges}, {@link lead},
 * {@link fitTruing}, {@link sensitivities} and {@link nominalImpact},
 * which return plain numbers, this function gives it (for an analysis,
 * pass `analysis.shot`). It lists every such table of the shot's `spin`,
 * whether or not the model reads it, and nothing for a projectile without
 * `spin`.
 *
 * @param shot - The shot.
 * @returns The two lists.
 * @throws {@link InvalidInputError} for an invalid shot.
 */
export function coefficientOrigins(shot: Shot): CoefficientOrigins {
  return call(() => wasm.coefficientOrigins(shot));
}

/**
 * The angle between the cylinder and the surface of the conical boattail
 * of a geometry: atan(½ (1 − base diameter)/boattail length), negative for
 * a flare.
 *
 * @param geometry - The projectile geometry.
 * @returns The angle, rad, or `undefined` for a geometry without a
 *   boattail or flare.
 * @throws {@link InvalidInputError} for an invalid geometry.
 */
export function boattailAngle(geometry: ProjectileGeometry): number | undefined {
  return call(() => wasm.boattailAngle(geometry));
}

/**
 * The normal force coefficient C_Nα of a body as a table, from its lift
 * force coefficient and its drag coefficient: C_Nα = C_Lα + C_D
 * (R. L. McCoy, *Modern Exterior Ballistics*, (13.72)). Experimental.
 *
 * The relation is that of the linear aerodynamic force at small yaw. With
 * a drag coefficient measured at yaw (a range value) the result is the
 * normal force at that yaw level, not at zero yaw.
 *
 * The result covers the Mach numbers common to both tables and nothing
 * beyond them: its ends are the ends of the common interval, and it has a
 * point at every Mach number of either table inside it. Its origin is the
 * strongest of the two (borrowed before estimated before given).
 *
 * @param liftForce - The lift force coefficient table.
 * @param drag - The drag coefficient of the same body as a table against
 *   Mach number, for the same reference area.
 * @param interpolation - The interpolation of the result.
 * @returns The normal force table.
 * @throws {@link InvalidInputError}: kind `CoefficientTablesDoNotOverlap`
 *   if the tables have no interval in common, kind
 *   `InvalidCoefficientTable` for an invalid table.
 */
export function normalForceTable(
  liftForce: CoefficientTable,
  drag: CoefficientTable,
  interpolation: Interpolation,
): CoefficientTable {
  return call(() => wasm.normalForceTable(liftForce, drag, interpolation));
}

/**
 * A moment coefficient about a centre of gravity shifted by `shift` on
 * the same external shape, as a table: Ĉ_M = C_M + Δ C_N (R. L. McCoy,
 * *Modern Exterior Ballistics*, Table 2.1). Experimental.
 *
 * It applies to the pair of the overturning moment and the normal force,
 * and to the pair of the Magnus moment and the Magnus force. **It is
 * exact only for one external shape**: the two centres of gravity must
 * belong to bodies with the same exterior, which nothing here can check.
 * The pitch damping moment is not transferred by this relation and no
 * function of this package transfers it.
 *
 * The result covers the Mach numbers common to both tables and nothing
 * beyond them, with a point at every Mach number of either table inside
 * the common interval; its origin is the strongest of the two. With
 * `"linear"` interpolation of all three tables it equals the transfer of
 * the two inputs at every Mach number; otherwise at its points only.
 *
 * @param moment - The moment coefficient table.
 * @param force - The force coefficient table of the same body
 *   ({@link normalForceTable} for the overturning moment).
 * @param shift - The shift of the centre of gravity in calibres, positive
 *   toward the tail: the new position minus the old one, both measured
 *   from the nose tip.
 * @param interpolation - The interpolation of the result.
 * @returns The transferred moment coefficient table.
 * @throws {@link InvalidInputError}: kind `CoefficientTablesDoNotOverlap`
 *   if the tables have no interval in common, kind `InvalidParameter` for
 *   a shift that is not finite, kind `InvalidCoefficientTable` for an
 *   invalid table.
 */
export function transferMomentCoefficient(
  moment: CoefficientTable,
  force: CoefficientTable,
  shift: number,
  interpolation: Interpolation,
): CoefficientTable {
  return call(() => wasm.transferMomentCoefficient(moment, force, shift, interpolation));
}

/**
 * The uncertainty of a transferred moment coefficient that comes from an
 * uncertain shift of the centre of gravity: an absolute term, fully
 * correlated across Mach number, with the profile σ C_N(M) at the points
 * of `force`. The transfer is linear in the shift, so for a given force
 * table no linearisation is involved. If the force table is uncertain too
 * and has a term of its own (as with
 * {@link borrowedNodeScatterUncertainties}), the product of the two errors
 * is in neither term: for independent errors of zero mean its variance is
 * (σ_N / C_N)² of the variance of this term, which for the reference
 * projectiles of this package, with their own pooled scatter of the lift
 * force, is at most 2.4 %. Experimental.
 *
 * @param force - The force coefficient table used in the transfer.
 * @param shiftStandardDeviation - The standard deviation of the shift,
 *   calibres: finite and positive. It is yours: there is no default. It
 *   contains the error of both centres of gravity.
 * @returns The uncertainty, for the transferred coefficient in an
 *   {@link UncertaintyAnalysis}.
 * @throws {@link InvalidInputError} for invalid input.
 */
export function shiftUncertainty(force: CoefficientTable, shiftStandardDeviation: number): CoefficientUncertainty {
  return call(() => wasm.shiftUncertainty(force, shiftStandardDeviation));
}

/**
 * The largest differences within the three groups of similar projectiles
 * of the reference data (the three caliber .50 projectiles, the two
 * 5.56 mm ball projectiles and the three 7.62 mm match bullets), beyond
 * which {@link borrowCoefficients} raises an `…OutsideStudy` warning:
 * lengths and the shift of the centre of gravity in calibres, the
 * boattail angle in degrees. They say how far the comparison of
 * {@link borrowCoefficients} looked, and nothing about accuracy.
 * Experimental.
 */
export const BORROW_STUDY_SPANS: {
  readonly totalLengthCalibers: number;
  readonly noseLengthCalibers: number;
  readonly boattailLengthCalibers: number;
  readonly boattailAngleDegrees: number;
  readonly meplatDiameterCalibers: number;
  readonly ogiveRadiusCalibers: number;
  readonly centerOfGravityShiftCalibers: number;
} = Object.freeze({
  totalLengthCalibers: 0.33,
  noseLengthCalibers: 0.17,
  boattailLengthCalibers: 0.23,
  boattailAngleDegrees: 3.5,
  meplatDiameterCalibers: 0.07,
  ogiveRadiusCalibers: 1.8,
  centerOfGravityShiftCalibers: 0.11,
});

/**
 * The dimensions of the dimensioned sketch of a reference projectile in
 * its report, in calibres, and the centre of gravity measured from the
 * nose tip. Experimental.
 *
 * @param id - The projectile's identifier.
 * @returns The dimensions; `null` for one the sketch does not give.
 * @throws {@link InvalidInputError} (kind `InvalidInput`) for an unknown
 *   identifier.
 */
export function referenceExternalShape(id: ReferenceProjectileId): ReferenceExternalShape {
  return call(() => wasm.referenceExternalShape(id));
}

/**
 * Takes the measured lift force and overturning moment coefficients of a
 * reference projectile for your own projectile. Experimental.
 *
 * **This is a named approximation, and nothing in this package uses it
 * unless you call it. The coefficients are another projectile's.** That
 * the two projectiles are similar enough is your claim: the library does
 * not verify it, does not choose the reference and refuses nothing.
 *
 * What is done, and only this:
 *
 * - the lift force coefficient C_Lα is the reference's, unchanged;
 * - the overturning moment coefficient C_Mα is the reference's,
 *   transferred to your centre of gravity: C_Mα + Δ C_Nα
 *   ({@link transferMomentCoefficient}), with C_Nα the reference's lift
 *   force plus its own printed drag coefficient at the same rounds (a
 *   range value, measured at the yaw of the rounds) and Δ your centre of
 *   gravity minus the reference's, both in calibres from the nose tip;
 * - nothing else is taken: mass, moments of inertia, drag and every other
 *   coefficient stay yours.
 *
 * The transfer is exact for two bodies of one external shape. For a
 * different shape nothing is exact: no correction for length, nose,
 * boattail, diameter or Reynolds number is made, and laying the nose tips
 * on one another is a choice. `differences` gives the differences between
 * the two bodies as numbers and `warnings` what you should know
 * ({@link BorrowWarning}).
 *
 * How far this was compared with measurements: only by predicting one
 * projectile of the reference data from another. For similar shapes of
 * one calibre (eight ordered pairs, one to five nodes each) the
 * transferred C_Mα differed from the measured one by 0.1 to 2.8 % (root
 * mean square, worst node 3.2 %) above Mach 1.2 and by 1.7 to 6.5 % (worst
 * node 8.6 %) below; C_Lα by 3 to 15 % (worst node 26 %), which is the
 * size of the scatter of the measured C_Lα itself; with a nose longer or
 * shorter by half a calibre the transferred C_Mα was wrong by 12 to 15 %.
 * These are measured disagreements between ten projectiles from one
 * range, not a bound and not a validation for any other bullet; they
 * support no threshold of similarity and no default uncertainty. The
 * project's README has the full table.
 *
 * **Nothing is extrapolated.** The tables exist only over `machRange`,
 * the Mach numbers where the reference has both coefficients (for the
 * 7.62 mm references at most Mach 2.21, about 752 m/s at sea level and
 * 15 °C). A trajectory that leaves it stops with an
 * {@link OutOfRangeError}.
 *
 * To use the tables, spread them into your spin description:
 * `{ ...spin, liftForce: borrowed.liftForce, overturningMoment:
 * borrowed.overturningMoment }`. They carry their `origin`, so every
 * {@link TrajectoryPoint}, {@link MonteCarloResult} and
 * {@link ErrorBudget} computed with them lists the two coefficients as
 * borrowed. For an uncertainty analysis see
 * {@link borrowedNodeScatterUncertainties} and {@link shiftUncertainty}
 * (with `normalForce`); the difference of the two shapes has no
 * constructor and no default. Results that are plain numbers
 * ({@link zero}, {@link zeroRanges}, {@link lead}, {@link fitTruing},
 * {@link sensitivities}, {@link nominalImpact}) carry no such list: call
 * {@link coefficientOrigins} with the shot.
 *
 * `normalForce` is marked as borrowed too, so that an overturning moment
 * you transfer with it for another shift
 * ({@link transferMomentCoefficient}) is marked, also when the moment
 * table is the unmarked one of {@link referenceSpinProperties}.
 *
 * @param id - The identifier of the reference projectile.
 * @param own - Your projectile: its geometry and centre of gravity.
 * @returns The borrowed tables, the differences and the warnings.
 * @throws {@link InvalidInputError} for an unknown identifier or an
 *   invalid projectile (kind `InvalidParameter` for a centre of gravity
 *   outside the body).
 * @throws {@link NotAvailableError} (kind `ReferenceDataNotAvailable`)
 *   for a reference without coefficient tables or without a printed drag
 *   for a round of a lift force node.
 */
export function borrowCoefficients(id: ReferenceProjectileId, own: OwnProjectile): BorrowedCoefficients {
  return call(() => wasm.borrowCoefficients(id, own));
}

/**
 * The scatter of the reference's nodes as terms of an uncertainty
 * analysis of the tables of {@link borrowCoefficients}, from standard
 * deviations of a single round that you give. Experimental.
 *
 * The first term is the scatter of the overturning moment nodes
 * (independent from node to node, `momentRoundStandardDeviation`/√n for a
 * node of n rounds). Then one term for each lift force node of the
 * reference, in increasing order of Mach number: the error
 * `liftRoundStandardDeviation`/√n of that node, which changes the
 * borrowed C_Lα near the node and, through the normal force of the
 * transfer, the borrowed C_Mα by Δ times as much, with one deviate and
 * the sign of Δ. Each such term falls linearly to zero at the
 * neighbouring nodes. With a shift of zero these terms contain the lift
 * force only.
 *
 * There are no defaults for the two numbers: they can be the pooled
 * {@link referenceRepeatShotScatter} of the reference (with its few
 * degrees of freedom in mind) or your own. The terms cover the random
 * part of the reference's nodes only. They do not contain the scatter of
 * the drag in the normal force, the bias of nodes not reduced to zero
 * yaw, the error of the straight lines between nodes, the uncertainty of
 * the shift ({@link shiftUncertainty}), or the difference of the two
 * shapes.
 *
 * @param id - The identifier of the reference projectile.
 * @param own - Your projectile, as given to {@link borrowCoefficients}.
 * @param liftRoundStandardDeviation - The standard deviation of C_Lα of
 *   one round: finite and positive.
 * @param momentRoundStandardDeviation - The standard deviation of C_Mα of
 *   one round: finite and positive.
 * @returns The terms, to put first in `coefficientUncertainties`.
 * @throws As {@link borrowCoefficients}, and {@link InvalidInputError}
 *   unless both numbers are finite and positive.
 */
export function borrowedNodeScatterUncertainties(
  id: ReferenceProjectileId,
  own: OwnProjectile,
  liftRoundStandardDeviation: number,
  momentRoundStandardDeviation: number,
): CoefficientTerm[] {
  return call(() =>
    wasm.borrowedNodeScatterUncertainties(id, own, liftRoundStandardDeviation, momentRoundStandardDeviation),
  );
}

/**
 * The version of the Rust library compiled into the WebAssembly module.
 * It equals {@link VERSION}.
 */
export function libraryVersion(): string {
  return call(() => wasm.version());
}
