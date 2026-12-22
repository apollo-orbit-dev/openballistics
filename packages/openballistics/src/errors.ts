// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

/**
 * The details of an error, by kind. Numeric fields are in SI units (m, s,
 * K, m/s); `min` and `max` bound the valid range of the requested value.
 *
 * - `NotInitialized`: a function was called before {@link init} finished.
 * - `InvalidInput`: an input object has a missing, unknown or mistyped
 *   field, or an inconsistent combination of fields.
 * - `InvalidParameter`: a value is outside its valid range.
 * - `InvalidDragTable`, `InvalidCoefficientTable`: a drag or coefficient
 *   table failed validation.
 * - `MissingProjectileData`: a calculation needs projectile data (such as
 *   a coefficient table) that were not given.
 * - `GyroscopicallyUnstable`: the linear theory (or the yaw of repose)
 *   does not apply because the projectile is gyroscopically unstable.
 * - `CoefficientPerturbationInvalid`: a sample of an uncertain coefficient
 *   table gave a node value from which no table can be built
 *   (`coefficient`; `mach` of the node; its `nominal` and `perturbed`
 *   value; `reason`).
 * - `YawOutOfRange`: a yaw-dependent coefficient table was evaluated beyond
 *   its angles (`yaw`, `max` in rad).
 * - `YawOfReposeTooLarge`: the yaw of repose exceeds the shot's
 *   `yawOfReposeLimit` (`yaw`, `max` in rad).
 * - `YawOfReposeNotConverged`: the yaw of repose of the modified point-mass
 *   model did not converge (`relativeChange`: the last relative change).
 * - `DragCorrectionOutOfRange`: a fit's drag-correction knots do not span
 *   the Mach numbers flown (`mach`, knots `min` to `max`).
 * - `MachOutOfRange`, `AltitudeOutOfRange`, `WindHeightOutOfRange`,
 *   `TemperatureOutOfRange`: a model was evaluated outside its range.
 * - `DragEstimateMachUnverified`: the drag estimator was asked for a Mach
 *   number in the band just above Mach 1 (`min` to `max`, open) where its
 *   head drag could not be verified, so it is not estimated there.
 * - `DragTableSpansUnverifiedBand`: a drag table was asked for from
 *   estimated points on both sides of that band (`min` to `max`).
 * - `GravityHeightOutOfRange`: normal gravity was evaluated at a height
 *   above the WGS 84 ellipsoid (`height`, m) outside `min` to `max`.
 * - `NotMovingDownrange`: the projectile stopped moving along the line of
 *   sight before the last requested range.
 * - `BandBoundaryReversal`: ballistic-coefficient bands trap the airspeed
 *   on a band bound.
 * - `WindBoundarySliding`: the projectile is held on a wind discontinuity
 *   (at `horizontalRange`, m): it has no horizontal speed there, or one the
 *   wind beyond stops within about 1e-13 m, and the wind on each side moves
 *   it back toward the other, so it would slide along the discontinuity.
 * - `NonFiniteState`: the projectile state became NaN or infinite.
 * - `StepSizeTooSmall`, `TooManySteps`, `EventNotConverged`: the
 *   integration could not complete.
 * - `ZeroNotConverged`, `LeadNotConverged`: an iteration did not converge.
 * - `ParametersNotIdentifiable`: a fit's observations cannot determine
 *   the fitted parameter `index` (named `parameter`); see `reason`.
 * - `CorrectionLimitedByTable`: a fitted shift of the centre of gravity
 *   (the fitted parameter `index`, named `parameter`) is stopped by a value
 *   of the overturning moment table at the Mach number `mach`, which is
 *   outside those, at the muzzle and at the observation distances, of the
 *   shots that use that table: the shift and its confidence interval must leave every
 *   value of the table with its sign, over the whole table. `interval` is
 *   true if it is an end of the confidence interval of the fitted shift
 *   that reaches the value, false if the iteration itself does.
 * - `FitNotConverged`: a fit did not converge (`iterations`, `chiSquared`).
 * - `SpecialFunctionNotConverged`: a statistical function or matrix
 *   decomposition did not converge (`function`).
 * - `RegionNotNested`: an insert or cavity of a body is not inside it: it
 *   extends beyond the outer profile, or crosses the surface of an earlier
 *   insert or cavity that it enters (`axialPosition`, m; see `reason`).
 * - `CoefficientTablesDoNotOverlap`: two coefficient tables that one
 *   table is to be formed from have no interval of Mach numbers in common
 *   (`first` and `second`: the lowest and highest Mach number of each).
 * - `ReferenceDataNotAvailable`: the report of a reference projectile does
 *   not give what was asked for (`projectile`, as the report names it;
 *   `quantity`; `reason`). Nothing is estimated in its place. Thrown as
 *   a {@link NotAvailableError}: the input was valid.
 * - `Spin73CoefficientWithheld`: a SPIN-73 coefficient table was asked for
 *   over Mach numbers where the estimator does not provide that
 *   coefficient for the geometry (`coefficient`; first and last Mach
 *   number concerned, `min` and `max`; `reason`), because part of the
 *   method could not be recovered from the available copy of its report.
 *   Nothing is estimated in its place. Thrown as a
 *   {@link NotAvailableError}: the input was valid.
 * - `Moore72GeometryWithheld`: the Moore 1972 normal-force estimator is
 *   not offered for a feature of the body given (`feature`; `reason`): a
 *   pointed nose, a rotating band, no boattail and the like. Nothing is
 *   estimated in its place. Thrown as a {@link NotAvailableError}.
 * - `Moore72SpeedOfSoundMissing`: a Moore 1972 lift force table was asked
 *   for a projectile with a velocity-banded ballistic coefficient without
 *   `speedOfSound`.
 * - `Moore72LiftForceStep`: a Moore 1972 lift force table was asked for
 *   with an interpolation other than `"linear"` and the projectile's drag
 *   coefficient steps inside the table (`mach`: the upper side of the
 *   first step): at a velocity band bound or at a zone limit of the
 *   `"ingalls"` or `"smallSphere"` drag model. Pass
 *   `interpolation: "linear"`.
 * - `Other`: an error kind added to the library after this package's
 *   mapping; see the message.
 */
export type ErrorDetails =
  | { readonly kind: "NotInitialized" }
  | { readonly kind: "InvalidInput" }
  | {
      readonly kind: "InvalidParameter";
      readonly parameter: string;
      readonly value: number;
      readonly expected: string;
    }
  | { readonly kind: "InvalidDragTable"; readonly reason: string; readonly row: number }
  | { readonly kind: "MachOutOfRange"; readonly mach: number; readonly min: number; readonly max: number }
  | { readonly kind: "DragTableSpansUnverifiedBand"; readonly min: number; readonly max: number }
  | {
      readonly kind: "DragEstimateMachUnverified";
      readonly mach: number;
      readonly min: number;
      readonly max: number;
    }
  | {
      readonly kind: "DragCorrectionOutOfRange";
      readonly mach: number;
      readonly min: number;
      readonly max: number;
    }
  | {
      readonly kind: "AltitudeOutOfRange";
      readonly altitude: number;
      readonly min: number;
      readonly max: number;
    }
  | {
      readonly kind: "GravityHeightOutOfRange";
      readonly height: number;
      readonly min: number;
      readonly max: number;
    }
  | {
      readonly kind: "WindHeightOutOfRange";
      readonly height: number;
      readonly min: number;
      readonly max: number;
    }
  | {
      readonly kind: "TemperatureOutOfRange";
      readonly temperature: number;
      readonly min: number;
      readonly max: number;
    }
  | { readonly kind: "RegionNotNested"; readonly reason: string; readonly axialPosition: number }
  | { readonly kind: "NotMovingDownrange"; readonly range: number }
  | { readonly kind: "BandBoundaryReversal"; readonly bound: number; readonly time: number }
  | { readonly kind: "WindBoundarySliding"; readonly horizontalRange: number; readonly time: number }
  | { readonly kind: "NonFiniteState"; readonly time: number }
  | { readonly kind: "StepSizeTooSmall"; readonly time: number }
  | { readonly kind: "TooManySteps"; readonly limit: number }
  | { readonly kind: "EventNotConverged"; readonly time: number }
  | { readonly kind: "ZeroNotConverged"; readonly residual: number }
  | { readonly kind: "LeadNotConverged"; readonly residual: number }
  | { readonly kind: "InvalidCoefficientTable"; readonly reason: string; readonly row: number }
  | { readonly kind: "MissingProjectileData"; readonly data: string }
  | { readonly kind: "GyroscopicallyUnstable"; readonly stabilityFactor: number }
  | {
      readonly kind: "CoefficientPerturbationInvalid";
      readonly coefficient: string;
      readonly mach: number;
      readonly nominal: number;
      readonly perturbed: number;
      readonly reason: string;
    }
  | { readonly kind: "YawOutOfRange"; readonly yaw: number; readonly min: number; readonly max: number }
  | { readonly kind: "YawOfReposeNotConverged"; readonly relativeChange: number }
  | { readonly kind: "YawOfReposeTooLarge"; readonly yaw: number; readonly max: number }
  | { readonly kind: "SpecialFunctionNotConverged"; readonly function: string }
  | {
      readonly kind: "ParametersNotIdentifiable";
      readonly parameter: string;
      readonly index: number;
      readonly reason: string;
    }
  | {
      readonly kind: "CorrectionLimitedByTable";
      readonly parameter: string;
      readonly index: number;
      readonly mach: number;
      readonly interval: boolean;
    }
  | { readonly kind: "FitNotConverged"; readonly iterations: number; readonly chiSquared: number }
  | {
      readonly kind: "ReferenceDataNotAvailable";
      readonly projectile: string;
      readonly quantity: string;
      readonly reason: string;
    }
  | {
      readonly kind: "Spin73CoefficientWithheld";
      readonly coefficient: string;
      readonly min: number;
      readonly max: number;
      readonly reason: string;
    }
  | { readonly kind: "Moore72GeometryWithheld"; readonly feature: string; readonly reason: string }
  | { readonly kind: "Moore72SpeedOfSoundMissing" }
  | { readonly kind: "Moore72LiftForceStep"; readonly mach: number }
  | {
      readonly kind: "CoefficientTablesDoNotOverlap";
      readonly first: readonly [number, number];
      readonly second: readonly [number, number];
    }
  | { readonly kind: "Other" };

/** The kind of an error: a stable name. */
export type ErrorKind = ErrorDetails["kind"];

/**
 * The base class of every error thrown by this package. `kind` names the
 * error and `details` carries its fields.
 */
export class OpenBallisticsError extends Error {
  /** The kind of error. */
  readonly kind: ErrorKind;
  /** The error's fields, discriminated by `kind`. */
  readonly details: ErrorDetails;

  /** Creates an error from its details and message. */
  constructor(details: ErrorDetails, message: string) {
    super(message);
    this.name = new.target.name;
    this.kind = details.kind;
    this.details = details;
  }
}

/**
 * An input object or value is invalid (kinds `InvalidInput`,
 * `InvalidParameter`, `InvalidDragTable`, `InvalidCoefficientTable`,
 * `MissingProjectileData`, `RegionNotNested`, `Moore72SpeedOfSoundMissing`,
 * `Moore72LiftForceStep`, `CoefficientTablesDoNotOverlap`), or a fit's observations cannot determine its
 * parameters (`ParametersNotIdentifiable`, `CorrectionLimitedByTable`).
 */
export class InvalidInputError extends OpenBallisticsError {}

/**
 * The request was valid, but what was asked for does not exist in what the
 * library holds. Kind `ReferenceDataNotAvailable`: the report of a
 * reference projectile does not give the quantity; no other input for the
 * same projectile would succeed, and `details` names the projectile, the
 * quantity and the reason. Kind `Spin73CoefficientWithheld`: the SPIN-73
 * estimator does not provide the coefficient over the Mach numbers asked
 * for, for that geometry; `details` names the coefficient, the Mach
 * numbers and the reason. Kind `Moore72GeometryWithheld`: the Moore 1972
 * estimator is not offered for the body given; `details` names the
 * feature and the reason. Nothing is estimated in place of what is
 * missing.
 */
export class NotAvailableError extends OpenBallisticsError {}

/**
 * A model was evaluated outside its valid range (kinds `MachOutOfRange`,
 * `DragCorrectionOutOfRange`, `DragEstimateMachUnverified`,
 * `DragTableSpansUnverifiedBand`,
 * `AltitudeOutOfRange`, `GravityHeightOutOfRange`, `WindHeightOutOfRange`,
 * `TemperatureOutOfRange`,
 * `YawOutOfRange`, `YawOfReposeTooLarge`, `GyroscopicallyUnstable`,
 * `CoefficientPerturbationInvalid`).
 */
export class OutOfRangeError extends OpenBallisticsError {}

/**
 * A numerical method did not complete or converge (kinds
 * `StepSizeTooSmall`, `TooManySteps`, `EventNotConverged`,
 * `ZeroNotConverged`, `LeadNotConverged`, `YawOfReposeNotConverged`,
 * `FitNotConverged`, `SpecialFunctionNotConverged`).
 */
export class ConvergenceError extends OpenBallisticsError {}

/**
 * The trajectory cannot be continued (kinds `NotMovingDownrange`,
 * `BandBoundaryReversal`, `WindBoundarySliding`, `NonFiniteState`).
 */
export class TrajectoryError extends OpenBallisticsError {}

const CATEGORY: { readonly [K in ErrorKind]: typeof OpenBallisticsError } = {
  NotInitialized: OpenBallisticsError,
  InvalidInput: InvalidInputError,
  InvalidParameter: InvalidInputError,
  InvalidDragTable: InvalidInputError,
  MachOutOfRange: OutOfRangeError,
  DragCorrectionOutOfRange: OutOfRangeError,
  DragEstimateMachUnverified: OutOfRangeError,
  DragTableSpansUnverifiedBand: OutOfRangeError,
  AltitudeOutOfRange: OutOfRangeError,
  GravityHeightOutOfRange: OutOfRangeError,
  WindHeightOutOfRange: OutOfRangeError,
  TemperatureOutOfRange: OutOfRangeError,
  NotMovingDownrange: TrajectoryError,
  BandBoundaryReversal: TrajectoryError,
  WindBoundarySliding: TrajectoryError,
  NonFiniteState: TrajectoryError,
  StepSizeTooSmall: ConvergenceError,
  TooManySteps: ConvergenceError,
  EventNotConverged: ConvergenceError,
  ZeroNotConverged: ConvergenceError,
  LeadNotConverged: ConvergenceError,
  InvalidCoefficientTable: InvalidInputError,
  MissingProjectileData: InvalidInputError,
  GyroscopicallyUnstable: OutOfRangeError,
  CoefficientPerturbationInvalid: OutOfRangeError,
  YawOutOfRange: OutOfRangeError,
  YawOfReposeNotConverged: ConvergenceError,
  YawOfReposeTooLarge: OutOfRangeError,
  SpecialFunctionNotConverged: ConvergenceError,
  ParametersNotIdentifiable: InvalidInputError,
  CorrectionLimitedByTable: InvalidInputError,
  FitNotConverged: ConvergenceError,
  RegionNotNested: InvalidInputError,
  ReferenceDataNotAvailable: NotAvailableError,
  Spin73CoefficientWithheld: NotAvailableError,
  Moore72GeometryWithheld: NotAvailableError,
  Moore72SpeedOfSoundMissing: InvalidInputError,
  Moore72LiftForceStep: InvalidInputError,
  CoefficientTablesDoNotOverlap: InvalidInputError,
  Other: OpenBallisticsError,
};

function isKind(kind: unknown): kind is ErrorKind {
  return typeof kind === "string" && Object.prototype.hasOwnProperty.call(CATEGORY, kind);
}

/**
 * Converts a value thrown by the WebAssembly module (a plain object with
 * `kind`, `message` and fields) to an {@link OpenBallisticsError}. Other
 * values (such as a JavaScript `RangeError`) are returned unchanged.
 * @internal
 */
export function fromThrown(thrown: unknown): unknown {
  if (typeof thrown !== "object" || thrown === null) return thrown;
  const record = thrown as { readonly kind?: unknown; readonly message?: unknown };
  if (!isKind(record.kind) || typeof record.message !== "string") return thrown;
  const { name: _name, message, ...fields } = thrown as Record<string, unknown>;
  const Category = CATEGORY[record.kind];
  return new Category(fields as ErrorDetails, message as string);
}
