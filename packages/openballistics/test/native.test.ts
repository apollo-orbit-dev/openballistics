// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Determinism check: the WebAssembly build, called through this package,
// must reproduce the native Rust results to 1e-12 relative (or 1e-12
// absolute for values within 1e-12 of zero). The native results come from
// running the Rust example `export_reference` at test time; they are never
// stored. The scenarios below describe the same shots as that example,
// built independently with this package's input objects, so the comparison
// also checks the conversion of every input kind.

import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { beforeAll, describe, expect, it } from "vitest";
import {
  type AerodynamicCoefficients,
  type Body,
  type CoefficientTable,
  type TrajectoryPoint,
  type DragModel,
  type Interpolation,
  type Observation,
  type ProjectileGeometry,
  type Shot,
  type UncertaintyAnalysis,
  type Moore72Geometry,
  type Spin73Geometry,
  type SpinProperties,
  type TruingConfiguration,
  type YawOfRepose,
  VERSION,
  aerodynamicJump,
  boattailAngle,
  normalForceTable,
  shiftUncertainty,
  transferMomentCoefficient,
  airAt,
  ballisticCoefficientFromVelocities,
  convertBallisticCoefficient,
  coefficientOrigins,
  correctedSpinProperties,
  dragCoefficient,
  estimateDrag,
  MOORE72_MACH_RANGE,
  MOORE72_SAMPLE_MACH_SPAN,
  estimateMoore72,
  estimateSpin73,
  moore72CoefficientTable,
  ownDragCoefficient,
  moore72CoefficientsAt,
  estimatedDragTable,
  REPORT_MACH_NUMBERS,
  SPIN73_MACH_NUMBERS,
  SPIN73_MAGNUS_MOMENT_PROBABLE_ERRORS,
  SPIN73_PITCH_DAMPING_PROBABLE_ERRORS,
  errorBudget,
  expectedTruingPrecision,
  fitTruing,
  init,
  lead,
  linearStability,
  linearStabilityFromParameters,
  massProperties,
  MILLER_REFERENCE_AIR_DENSITY,
  MILLER_REFERENCE_MUZZLE_VELOCITY,
  millerStabilityFactor,
  millerTwistFor,
  monteCarlo,
  muzzleVelocityAt,
  nominalImpact,
  normalGravity,
  profileFromGeometry,
  radiusAt,
  sensitivities,
  spin73MagnusMomentUncertainty,
  spin73PitchDampingUncertainty,
  standardDeviationFromProbableError,
  spin73CoefficientTable,
  trajectory,
  truedCoefficientUncertainties,
  units,
  zero,
  zeroRanges,
} from "../src/index.js";

const REPOSITORY_ROOT = fileURLToPath(new URL("../../../", import.meta.url));
const RELATIVE_TOLERANCE = 1e-12;
const ABSOLUTE_TOLERANCE = 1e-12;

type Json = number | string | boolean | null | Json[] | { [key: string]: Json };

let reference: { [key: string]: Json };

beforeAll(async () => {
  await init();
  const output = execFileSync(
    "cargo",
    ["run", "--quiet", "--package", "openballistics", "--features", "six-dof", "--example", "export_reference"],
    { cwd: REPOSITORY_ROOT, encoding: "utf8", maxBuffer: 64 * 1024 * 1024 },
  );
  reference = JSON.parse(output) as { [key: string]: Json };
});

interface Comparison {
  numbers: number;
}

/** Compares `actual` with `expected` recursively, collecting mismatches. */
function compare(path: string, actual: unknown, expected: Json, stats: Comparison, failures: string[]): void {
  if (typeof expected === "number") {
    if (typeof actual !== "number") {
      failures.push(`${path}: expected a number, got ${String(actual)}`);
      return;
    }
    stats.numbers++;
    if (Object.is(actual, expected)) return;
    const difference = Math.abs(actual - expected);
    const relative = difference / Math.abs(expected);
    if (!(difference <= ABSOLUTE_TOLERANCE || relative <= RELATIVE_TOLERANCE)) {
      failures.push(`${path}: ${actual} differs from native ${expected} (relative ${relative})`);
    }
    return;
  }
  if (Array.isArray(expected)) {
    if (!Array.isArray(actual) || actual.length !== expected.length) {
      failures.push(`${path}: expected an array of ${expected.length}, got ${JSON.stringify(actual)}`);
      return;
    }
    expected.forEach((e, i) => compare(`${path}[${i}]`, actual[i], e, stats, failures));
    return;
  }
  if (typeof expected === "object" && expected !== null) {
    if (typeof actual !== "object" || actual === null) {
      failures.push(`${path}: expected an object, got ${String(actual)}`);
      return;
    }
    const actualRecord = actual as Record<string, unknown>;
    const expectedKeys = Object.keys(expected).sort();
    const actualKeys = Object.keys(actualRecord).sort();
    if (JSON.stringify(expectedKeys) !== JSON.stringify(actualKeys)) {
      failures.push(`${path}: keys ${actualKeys.join(",")} differ from native ${expectedKeys.join(",")}`);
      return;
    }
    for (const key of expectedKeys) {
      compare(`${path}.${key}`, actualRecord[key], expected[key] as Json, stats, failures);
    }
    return;
  }
  if (actual !== expected) failures.push(`${path}: ${String(actual)} differs from native ${String(expected)}`);
}

// The same arbitrary drag curve as the Rust example (not a published drag
// function).
const DRAG_POINTS: readonly (readonly [number, number])[] = [
  [0.0, 0.2],
  [0.5, 0.21],
  [0.8, 0.23],
  [0.9, 0.28],
  [1.0, 0.38],
  [1.1, 0.4],
  [1.5, 0.36],
  [2.0, 0.32],
  [3.0, 0.27],
];

const table = (interpolation: Interpolation): DragModel => ({ kind: "table", points: DRAG_POINTS, interpolation });

const meters = (step: number, count: number): number[] => Array.from({ length: count + 1 }, (_, i) => step * i);
const yards = (step: number, count: number): number[] =>
  Array.from({ length: count + 1 }, (_, i) => units.fromYards(step * i));

const rifle: Shot = {
  projectile: {
    drag: table("monotoneCubic"),
    ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.25) },
    mass: units.fromGrains(150),
  },
  atmosphere: { kind: "armyStandardMetro" },
  muzzleVelocity: units.fromFeetPerSecond(2800),
  elevation: units.fromMoa(5),
  sightHeight: units.fromInches(1.5),
};

// The same arbitrary coefficient curves as the Rust example (not data for
// any real bullet).
const spin: SpinProperties = {
  mass: units.fromGrains(168),
  diameter: units.fromInches(0.308),
  axialMomentOfInertia: units.fromPoundSquareInches(0.00025),
  transverseMomentOfInertia: units.fromPoundSquareInches(0.0018),
  twist: { length: units.fromInches(11), direction: "right" },
  spinDamping: { points: [[0, -0.015], [1, -0.01], [3, -0.006]] },
  overturningMoment: {
    points: [
      [0, 3.0],
      [0.95, 3.45],
      [1.2, 3.1],
      [3, 2.5],
    ],
    interpolation: "linear",
  },
  liftForce: { points: [[0, 1.7], [1, 1.4], [3, 3.0]] },
  pitchDamping: { points: [[0, 1.0], [1.2, -3.0], [3, -8.0]] },
  magnusMoment: { points: [[0, -2.0], [3, -0.3]] },
};

// The further (equally arbitrary) data of the modified point-mass model.
const modifiedSpin: SpinProperties = {
  ...spin,
  magnusForce: { points: [[0, 0.4], [3, 0.2]] },
  yawDrag: { points: [[0, 2.9], [1.2, 6.5], [3, 4.0]] },
  overturningMomentYawTerm: { points: [[0, -4.3], [3, -4.4]] },
  yawDependentMagnusMoment: {
    rows: [
      { mach: 0, points: [[0, -2.0], [units.fromDegrees(5), 0.05], [units.fromDegrees(20), 0.05]] },
      { mach: 1.1, points: [[0, -1.3], [units.fromDegrees(4), 0.05], [units.fromDegrees(20), 0.05]] },
      { mach: 3, points: [[0, -0.3], [units.fromDegrees(2), 0.1], [units.fromDegrees(20), 0.1]] },
    ],
  },
};

const modifiedShot = (yawOfRepose: YawOfRepose): Shot => ({
  projectile: {
    drag: table("monotoneCubic"),
    mass: units.fromGrains(168),
    diameter: units.fromInches(0.308),
    formFactor: 1.05,
    spin: modifiedSpin,
  },
  atmosphere: { kind: "standard" },
  muzzleVelocity: units.fromFeetPerSecond(2650),
  wind: {
    kind: "heightProfile",
    points: [
      [-20, { kind: "constant", downrange: -1, crossrange: 2 }],
      [40, { kind: "constant", downrange: 1, vertical: 0.2, crossrange: 5 }],
    ],
  },
  earthRotation: { latitude: units.fromDegrees(47), azimuth: units.fromDegrees(250) },
  elevation: units.fromMilliradians(9),
  model: { kind: "modifiedPointMass", yawOfRepose },
});

// The same data plus an (equally arbitrary) pitch damping force, with a
// tip-off, an initial yaw and custom tolerances.
const rigidShot: Shot = {
  ...modifiedShot("lieskeReiter"),
  projectile: {
    drag: table("monotoneCubic"),
    mass: units.fromGrains(168),
    diameter: units.fromInches(0.308),
    formFactor: 1.05,
    spin: { ...modifiedSpin, pitchDampingForce: { points: [[0, 0.5], [3, -0.5]] } },
  },
  integrator: { kind: "adaptive", axisTolerance: 1e-9, angularMomentumTolerance: 1e-8 },
  model: {
    kind: "sixDegreesOfFreedom",
    pitch: units.fromMilliradians(2),
    yaw: units.fromMilliradians(-1),
    angularVelocityAboutY: 10,
    angularVelocityAboutZ: -4,
  },
};

const coefficients: AerodynamicCoefficients = {
  drag: 0.33,
  liftForce: 2.7,
  overturningMoment: 2.6,
  pitchDamping: -8.0,
  magnusMoment: -0.2,
};

const DRAG_SHELL: ProjectileGeometry = {
  referenceDiameter: 0.155,
  totalLength: 5.65,
  noseLength: 3.01,
  headshape: 0.5,
  boundaryLayer: "turbulentTurbulent",
  boattailLength: 0.58,
  baseDiameter: 0.848,
  meplatDiameter: 0.09,
  bandDiameter: 1.02,
};

const DRAG_FLARED: ProjectileGeometry = {
  referenceDiameter: 0.0127,
  totalLength: 3.25,
  noseLength: 0.967,
  headshape: 0.3,
  boundaryLayer: "laminarTurbulent",
  boattailLength: 1.18,
  baseDiameter: 1.63,
  meplatDiameter: 0.2,
};

// A jacketed, polymer-tipped bullet with a hollow base: the tip spans the
// jacket's nose and the front of the core.
const mm = (value: number): number => value / 1000;
const TIPPED_BODY: Body = {
  profile: {
    start: { x: 0, radius: 0 },
    segments: [
      { kind: "arc", x: mm(21), radius: mm(3.91), arcRadius: mm(110), curvature: "convex" },
      { kind: "line", x: mm(29), radius: mm(3.91) },
      { kind: "line", x: mm(33.5), radius: mm(3.2) },
    ],
  },
  density: 8900,
  regions: [
    {
      profile: {
        start: { x: mm(6.5), radius: mm(1) },
        segments: [
          { kind: "tangentOgive", x: mm(21), radius: mm(3.2) },
          { kind: "line", x: mm(29), radius: mm(3.2) },
          { kind: "line", x: mm(33.5), radius: mm(2.5) },
        ],
      },
      density: 11340,
    },
    {
      profile: {
        start: { x: 0, radius: 0 },
        segments: [
          { kind: "arc", x: mm(5), radius: mm(1.2), arcRadius: mm(110), curvature: "convex" },
          { kind: "line", x: mm(5), radius: mm(0.6) },
          { kind: "line", x: mm(8), radius: mm(0.6) },
        ],
      },
      density: 1100,
    },
    // A hollow base, and an aluminium plug seated in it.
    {
      profile: {
        start: { x: mm(31.5), radius: mm(0.5) },
        segments: [{ kind: "arc", x: mm(33.5), radius: mm(1.8), arcRadius: mm(9), curvature: "concave" }],
      },
    },
    {
      profile: { start: { x: mm(32.5), radius: mm(0.4) }, segments: [{ kind: "line", x: mm(33.5), radius: mm(0.4) }] },
      density: 2700,
    },
  ],
};

/** Each scenario computes the value the Rust example prints under its name. */
const scenarios: Record<string, () => unknown> = {
  version: () => VERSION,

  vacuum: () =>
    trajectory(
      {
        projectile: { drag: { kind: "constant", dragCoefficient: 0.3 }, ballisticCoefficient: { value: 350 } },
        atmosphere: { kind: "uniform", density: 0, speedOfSound: 340, temperature: 288.15 },
        muzzleVelocity: 800,
        elevation: 0.01,
        sightHeight: 0.05,
      },
      meters(100, 10),
    ),

  tableMetro: () => trajectory(rifle, yards(100, 10)),

  siteWindCantInclined: () =>
    trajectory(
      {
        projectile: {
          drag: table("linear"),
          ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.3) },
          mass: units.fromGrams(11),
        },
        atmosphere: {
          kind: "site",
          altitude: 1500,
          pressure: 85000,
          temperature: units.fromCelsius(10),
          relativeHumidity: 0.5,
          carbonDioxideFraction: 0.00045,
        },
        muzzleVelocity: 850,
        muzzleAltitude: 1500,
        wind: { kind: "compass", speed: 5, fromDirection: units.fromDegrees(45), shotAzimuth: units.fromDegrees(10) },
        cant: units.fromDegrees(2),
        lineOfSightAngle: units.fromDegrees(8),
        lateralSightOffset: 0.01,
        windage: 0.0005,
        elevation: 0.004,
        sightHeight: 0.04,
      },
      meters(100, 8),
    ),

  bandedHeightProfileWind: () =>
    trajectory(
      {
        projectile: {
          drag: table("monotoneCubic"),
          ballisticCoefficient: {
            bands: [
              [0, units.fromPoundsPerSquareInch(0.22)],
              [500, units.fromPoundsPerSquareInch(0.24)],
              [700, units.fromPoundsPerSquareInch(0.25)],
            ],
          },
        },
        atmosphere: {
          kind: "site",
          altitude: 300,
          pressure: units.fromHectopascals(980),
          temperature: units.fromFahrenheit(75),
          dewPoint: units.fromFahrenheit(55),
        },
        muzzleVelocity: 820,
        muzzleAltitude: 300,
        wind: {
          kind: "heightProfile",
          points: [
            [-50, { kind: "constant", crossrange: 2 }],
            [50, { kind: "clock", speed: units.fromMilesPerHour(10), hours: 3.5 }],
          ],
        },
        elevation: units.fromMilliradians(3),
        sightHeight: 0.045,
      },
      meters(100, 10),
    ),

  densityAltitudeSegmentedWind: () =>
    trajectory(
      {
        projectile: {
          drag: table("monotoneCubic"),
          ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.28) },
        },
        atmosphere: {
          kind: "siteFromDensityAltitude",
          altitude: 1000,
          densityAltitude: units.fromFeet(5000),
          temperature: units.fromCelsius(25),
        },
        muzzleVelocity: 800,
        muzzleAltitude: 1000,
        wind: {
          kind: "rangeSegmented",
          segments: [
            [0, { kind: "clock", speed: 3, hours: 9 }],
            [250, { kind: "constant", downrange: -1, vertical: 0.5, crossrange: 4 }],
            [600, { kind: "compass", speed: 6, fromDirection: units.fromDegrees(270), shotAzimuth: units.fromDegrees(0) }],
          ],
        },
        elevation: units.fromMilliradians(4),
      },
      meters(100, 9),
    ),

  metroSiteFixedStep: () =>
    trajectory(
      {
        projectile: {
          drag: { kind: "constant", dragCoefficient: 0.25 },
          mass: units.fromGrains(230),
          diameter: units.fromInches(0.452),
          formFactor: 1.1,
        },
        atmosphere: {
          kind: "armyStandardMetro",
          altitude: units.fromFeet(4000),
          temperature: units.fromFahrenheit(40),
          pressure: units.fromInchesOfMercury(25.8),
        },
        muzzleVelocity: units.fromFeetPerSecond(860),
        muzzleAltitude: units.fromFeet(4000),
        wind: { kind: "constant", downrange: 1, vertical: -0.2, crossrange: -2 },
        integrator: { kind: "fixed", step: 1e-3 },
        gravity: 9.8,
        maxSteps: 100000,
        elevation: units.fromDegrees(0.3),
      },
      yards(25, 8),
    ),

  standardSteep: () =>
    trajectory(
      {
        projectile: {
          drag: table("monotoneCubic"),
          ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.2) },
        },
        atmosphere: { kind: "standard" },
        muzzleVelocity: 900,
        integrator: { kind: "adaptive", relativeTolerance: 1e-8, positionTolerance: 1e-6, velocityTolerance: 1e-6 },
        elevation: units.fromDegrees(30),
      },
      meters(500, 6),
    ),

  spinRotationJump: () =>
    trajectory(
      {
        projectile: {
          drag: table("monotoneCubic"),
          mass: units.fromGrains(168),
          diameter: units.fromInches(0.308),
          formFactor: 1.05,
          spin,
        },
        atmosphere: { kind: "standard" },
        muzzleVelocity: units.fromFeetPerSecond(2650),
        muzzleAltitude: 400,
        wind: { kind: "constant", downrange: -1, vertical: 0.3, crossrange: 4.5 },
        earthRotation: { latitude: units.fromDegrees(47), azimuth: units.fromDegrees(250) },
        aerodynamicJump: true,
        elevation: units.fromMilliradians(2.5),
        sightHeight: units.fromInches(1.7),
      },
      meters(100, 10),
    ),

  modifiedPointMass: () => ({
    lieskeReiter: trajectory(modifiedShot("lieskeReiter"), yards(100, 10)),
    classical: trajectory(modifiedShot("classical"), yards(100, 10)),
    bradley: trajectory(modifiedShot("bradley"), yards(100, 10)),
  }),

  sixDegreesOfFreedom: () => trajectory(rigidShot, yards(100, 8)),

  normalGravity: () => {
    const gravity = { latitude: units.fromDegrees(47), ellipsoidalHeight: 450, azimuth: units.fromDegrees(250) };
    return {
      pointMass: trajectory({ ...rifle, normalGravity: gravity }, yards(100, 10)),
      modifiedPointMass: trajectory(
        {
          projectile: modifiedShot("lieskeReiter").projectile,
          atmosphere: { kind: "standard" },
          muzzleVelocity: units.fromFeetPerSecond(2650),
          earthRotation: { latitude: units.fromDegrees(47), azimuth: units.fromDegrees(250) },
          normalGravity: gravity,
          elevation: units.fromMilliradians(9),
          model: { kind: "modifiedPointMass", yawOfRepose: "lieskeReiter" },
        },
        yards(100, 10),
      ),
      equator: normalGravity(0, 0),
      site: normalGravity(0.8, 1200),
    };
  },

  dragEstimate: () => ({
    shell: estimateDrag(DRAG_SHELL, REPORT_MACH_NUMBERS),
    flared: estimateDrag(DRAG_FLARED, [0.55, 0.93, 1.0, 1.3, 2.7, 4.6]),
    shellTable: (
      estimatedDragTable(DRAG_SHELL, REPORT_MACH_NUMBERS, {
        interpolation: "linear",
        interpolateUnverifiedBand: true,
      }) as { points: unknown }
    ).points,
    flaredSupersonicTable: (estimatedDragTable(DRAG_FLARED, [1.3, 2.7, 4.6]) as { points: unknown }).points,
  }),

  massProperties: () => {
    const flaredProfile = profileFromGeometry(DRAG_FLARED);
    return {
      tipped: massProperties(TIPPED_BODY),
      tipBase: radiusAt(TIPPED_BODY.profile, mm(5)),
      flaredProfile,
      flared: massProperties({ profile: flaredProfile, density: 7850 }),
    };
  },

  spin73: () => {
    const boattailed: Spin73Geometry = {
      referenceDiameter: 0.00782,
      totalLength: 4.7,
      noseLength: 2.3,
      boattailLength: 0.5,
      centerOfGravity: 2.98,
    };
    const long: Spin73Geometry = {
      referenceDiameter: 0.105,
      totalLength: 9,
      noseLength: 2,
      centerOfGravity: 5.05,
      meplatDiameter: 0.3,
      bandDiameter: 1.06,
    };
    return {
      boattailed: estimateSpin73(boattailed),
      long: estimateSpin73(long),
      magnusMomentTable: spin73CoefficientTable(boattailed, "magnusMoment").points,
      pitchDampingHighTable: spin73CoefficientTable(boattailed, "pitchDamping", {
        interpolation: "linear",
        machRange: [3, 5],
      }).points,
      longSpinDampingTable: spin73CoefficientTable(long, "spinDamping", { interpolation: "linear" }).points,
      // The package's own copies of the library's constants.
      machNumbers: SPIN73_MACH_NUMBERS,
      pitchDampingProbableErrors: SPIN73_PITCH_DAMPING_PROBABLE_ERRORS,
      magnusMomentProbableErrors: SPIN73_MAGNUS_MOMENT_PROBABLE_ERRORS,
    };
  },

  linearStability: () => ({
    state: linearStability(spin, coefficients, 1.2, 780, 17000),
    unstable: linearStabilityFromParameters({
      densityFactor: 2.1e-5,
      axialInertiaFactor: 9.2,
      transverseInertiaFactor: 1.24,
      spinRatio: 0.05,
      coefficients,
    }),
  }),

  millerStability: () => {
    const original = {
      mass: units.fromGrains(168),
      diameter: units.fromInches(0.308),
      length: units.fromInches(1.226),
      twist: { length: units.fromInches(12), direction: "right" as const },
    };
    const plasticTip = {
      mass: units.fromGrains(53),
      diameter: units.fromInches(0.224),
      length: units.fromInches(0.829),
      twist: { length: units.fromInches(12), direction: "left" as const },
      metalLength: units.fromInches(0.688),
      muzzleVelocity: units.fromFeetPerSecond(3900),
      airDensity: 1.31,
    };
    return {
      original: { stabilityFactor: millerStabilityFactor(original), twist: millerTwistFor(original, 2.0) },
      plasticTip: { stabilityFactor: millerStabilityFactor(plasticTip), twist: millerTwistFor(plasticTip, 1.4) },
      referenceMuzzleVelocity: MILLER_REFERENCE_MUZZLE_VELOCITY,
      referenceAirDensity: MILLER_REFERENCE_AIR_DENSITY,
    };
  },

  aerodynamicJump: () =>
    aerodynamicJump(spin, { muzzleVelocity: 800, mach: 2.3, density: 1.2, crosswind: 4, verticalWind: -1.5 }),

  zero: () => zero(rifle, units.fromYards(100), { height: 0.01, windage: -0.005 }),
  zeroDefaultOffset: () => zero(rifle, 300),
  zeroRanges: () => zeroRanges({ ...rifle, elevation: units.fromMilliradians(3) }, 1000, 0),
  zeroRangesOffset: () => zeroRanges({ ...rifle, elevation: units.fromMilliradians(3) }, 600, 0.1),
  lead: () => lead(rifle, 500, 3),

  air: () => ({
    standard: airAt({ kind: "standard" }, 2000),
    site: airAt({ kind: "site", altitude: 500, pressure: 95000, temperature: 295, relativeHumidity: 0.8 }, 1200),
    metro: airAt({ kind: "armyStandardMetro" }, 300),
  }),

  convertedBallisticCoefficient: () =>
    convertBallisticCoefficient(300, table("monotoneCubic"), { kind: "constant", dragCoefficient: 0.3 }, 1.2),
  dragCoefficient: () => dragCoefficient(table("monotoneCubic"), 0.95),

  moore72: () => {
    // A secant-ogive body by its profile; one calibre is 7.82 mm.
    const d = 0.00782;
    const ogival: Moore72Geometry = {
      kind: "profile",
      profile: {
        start: { x: 0.0 * d, radius: 0.09 * d },
        segments: [
          { kind: "arc", x: 2.16 * d, radius: 0.5 * d, arcRadius: 7.0 * d, curvature: "convex" },
          { kind: "line", x: 3.45 * d, radius: 0.5 * d },
          { kind: "line", x: 4.19 * d, radius: 0.3762 * d },
        ],
      },
      centerOfGravity: 2.39 * d,
    };
    const tabulated: Moore72Geometry = {
      kind: "points",
      referenceDiameter: 0.127,
      points: [
        [0.0, 0.0828], [0.395, 0.1711], [0.79, 0.2498], [1.1849, 0.3188], [1.58, 0.3784],
        [1.9749, 0.4287], [2.37, 0.4698], [2.7499, 0.5], [4.1997, 0.5], [5.2, 0.3683],
      ],
      nosePointCount: 8,
      centerOfGravityCalibers: 2.9,
    };
    const mooreSpin = {
      mass: 0.0113,
      diameter: d,
      axialMomentOfInertia: 7.2e-8,
      transverseMomentOfInertia: 7.4e-7,
      twist: { length: 0.3048, direction: "right" },
    } as const;
    const g1Banded = {
      drag: { kind: "g1" },
      ballisticCoefficient: {
        bands: [
          [0, 300],
          [300, 320],
        ],
      },
      spin: mooreSpin,
    } as const;
    return {
      ogival: estimateMoore72(ogival),
      tabulated: estimateMoore72(tabulated),
      at: moore72CoefficientsAt(ogival, 0.83),
      overturningMomentTable: moore72CoefficientTable(ogival, "overturningMoment").points,
      liftForceTable: moore72CoefficientTable(ogival, "liftForce", {
        projectile: { drag: { kind: "g7" }, ballisticCoefficient: { value: 150 }, spin: mooreSpin },
        interpolation: "linear",
      }).points,
      liftForceTableBandedG1: moore72CoefficientTable(ogival, "liftForce", {
        projectile: g1Banded,
        speedOfSound: 340,
        interpolation: "linear",
      }).points,
      ownDragCoefficient: [
        ownDragCoefficient(
          { drag: { kind: "g7" }, ballisticCoefficient: { value: 150 }, spin: mooreSpin },
          0.9,
          306,
        ),
        ownDragCoefficient(g1Banded, 0.85, 289),
        ownDragCoefficient(g1Banded, 0.9, 306),
      ],
      // The package's own copies of the library's constants.
      machRange: MOORE72_MACH_RANGE,
      sampleMachSpan: MOORE72_SAMPLE_MACH_SPAN,
    };
  },

  analyticDragCoefficients: () => {
    const mach = [0.0, 0.5, 0.8, 1.0, 1.0981, 1.1, 1.5, 2.4, 3.2];
    return {
      g1: [0.03, ...mach.slice(1), 4.0, 5.3].map((m) => dragCoefficient({ kind: "g1" }, m)),
      ingalls: mach.map((m) => dragCoefficient({ kind: "ingalls" }, m)),
      smallSphere: [...mach.slice(1), 4.0].map((m) => dragCoefficient({ kind: "smallSphere" }, m)),
    };
  },
  g1Trajectory: () =>
    trajectory(
      {
        projectile: { drag: { kind: "g1" }, ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.45) } },
        atmosphere: { kind: "standard" },
        muzzleVelocity: units.fromFeetPerSecond(2800),
        elevation: units.fromMoa(45),
      },
      yards(100, 15),
    ),
  standardDragCoefficients: () => {
    const mach = [0.0, 0.33, 0.7125, 0.9, 0.9625, 1.0, 1.0123, 1.45, 2.33, 4.1, 5.0];
    return {
      g2: mach.map((m) => dragCoefficient({ kind: "g2" }, m)),
      g5: mach.map((m) => dragCoefficient({ kind: "g5" }, m)),
      g6: mach.map((m) => dragCoefficient({ kind: "g6" }, m)),
      g7: mach.map((m) => dragCoefficient({ kind: "g7" }, m)),
      g8: mach.map((m) => dragCoefficient({ kind: "g8" }, m)),
    };
  },
  g7Trajectory: () =>
    trajectory(
      {
        projectile: { drag: { kind: "g7" }, ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.25) } },
        atmosphere: { kind: "standard" },
        muzzleVelocity: units.fromFeetPerSecond(2800),
        elevation: units.fromMoa(40),
      },
      yards(100, 12),
    ),
  ingallsTrajectory: () =>
    trajectory(
      {
        projectile: { drag: { kind: "ingalls" }, ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.3) } },
        atmosphere: { kind: "armyStandardMetro" },
        muzzleVelocity: units.fromFeetPerSecond(2800),
        elevation: units.fromMoa(60),
      },
      yards(100, 15),
    ),
  smallSphereTrajectory: () =>
    trajectory(
      {
        projectile: {
          drag: { kind: "smallSphere" },
          ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.107) },
        },
        atmosphere: { kind: "standard" },
        muzzleVelocity: units.fromFeetPerSecond(1500),
        elevation: units.fromMoa(30),
      },
      yards(50, 6),
    ),

  muzzleVelocity: () => ({
    linear: muzzleVelocityAt(
      {
        kind: "linear",
        referenceVelocity: units.fromFeetPerSecond(2800),
        referenceTemperature: units.fromFahrenheit(59),
        sensitivity: units.fromFeetPerSecondPerFahrenheit(1.2),
      },
      units.fromFahrenheit(90),
    ),
    table: muzzleVelocityAt(
      {
        kind: "table",
        points: [
          [units.fromCelsius(-10), 830],
          [units.fromCelsius(20), 850],
          [units.fromCelsius(40), 866],
        ],
      },
      units.fromCelsius(30),
    ),
  }),
};

// The truing and uncertainty scenarios of the Rust example: fixed
// synthetic observations, and a Monte Carlo run seeded with 42.
const truingShot: Shot = {
  projectile: { drag: table("monotoneCubic"), ballisticCoefficient: { value: 210 } },
  atmosphere: { kind: "standard" },
  muzzleVelocity: 850,
  sightHeight: 0.05,
  elevation: units.fromMilliradians(2.5),
};

const observations: readonly Observation[] = [
  { distance: 100, kind: "height", value: 0.129, uncertainty: 0.005 },
  { distance: 200, kind: "height", value: 0.145, uncertainty: 0.005 },
  { distance: 300, kind: "height", value: -0.012, uncertainty: 0.005 },
  { distance: 400, kind: "height", value: -0.386, uncertainty: 0.005 },
  { distance: 500, kind: "height", value: -0.988, uncertainty: 0.005 },
  { distance: 50, kind: "velocity", value: 815.6, uncertainty: 1 },
  { distance: 400, kind: "velocity", value: 640.1, uncertainty: 1 },
  { distance: 500, kind: "timeOfFlight", value: 0.7072, uncertainty: 0.0005 },
];

const analysis: UncertaintyAnalysis = {
  shot: { ...truingShot, wind: { kind: "constant", crossrange: 2 } },
  target: { distance: 400, shape: { kind: "rectangle", width: 0.5, height: 0.6 }, centerHeight: -0.35, centerWindage: 0.1 },
  inputs: {
    muzzleVelocity: { kind: "normal", mean: 850, standardDeviation: 4 },
    ballisticCoefficientScale: { kind: "uniform", low: 0.97, high: 1.03 },
    windDownrange: { kind: "normal", mean: 0, standardDeviation: 1 },
    windVertical: { kind: "uniform", low: -0.5, high: 0.5 },
    windCrossrange: { kind: "normal", mean: 0, standardDeviation: 1.5 },
    temperature: { kind: "normal", mean: 290, standardDeviation: 2 },
    pressure: { kind: "normal", mean: 95000, standardDeviation: 300 },
    relativeHumidity: { kind: "uniform", low: 0.3, high: 0.7 },
    elevation: { kind: "normal", mean: 0, standardDeviation: 1e-4 },
    windage: { kind: "normal", mean: 0, standardDeviation: 1e-4 },
    cant: { kind: "uniform", low: -0.02, high: 0.02 },
    range: { kind: "normal", mean: 400, standardDeviation: 2 },
  },
  siteConditions: { altitude: 600, pressure: 95000, temperature: 290, relativeHumidity: 0.5 },
  confidenceLevel: 0.9,
};

scenarios.truing = () =>
  fitTruing([{ shot: truingShot, observations }], { muzzleVelocity: true, ballisticCoefficientScale: true });
scenarios.truingDrag = () =>
  fitTruing([{ shot: truingShot, observations }], {
    muzzleVelocity: true,
    dragCorrectionKnots: [1.4, 2.0, 2.6],
    observationUncertainty: "relativeOnly",
    confidenceLevel: 0.9,
  });
scenarios.velocityPair = () =>
  ballisticCoefficientFromVelocities(truingShot, { distance: 0, velocity: 842 }, { distance: 400, velocity: 640.1 }, 1.5);
scenarios.monteCarlo = () => monteCarlo(analysis, 64, 42, [0.05, 0.5, 0.95]);
scenarios.sensitivities = () => sensitivities(analysis);
scenarios.errorBudget = () => errorBudget(analysis);
scenarios.nominalImpact = () => nominalImpact(analysis);

// Uncertain coefficient tables on the modified point-mass scenario: a
// shared term, a term independent across Mach number, a uniform one-sided
// term and a profile of knots, with failed samples counted.
const coefficientAnalysis: UncertaintyAnalysis = {
  shot: {
    projectile: modifiedShot("lieskeReiter").projectile,
    atmosphere: { kind: "standard" },
    muzzleVelocity: units.fromFeetPerSecond(2650),
    elevation: units.fromMilliradians(9),
    model: { kind: "modifiedPointMass", yawOfRepose: "lieskeReiter" },
  },
  target: { distance: 400, shape: { kind: "circle", radius: 0.3 }, centerHeight: 2.06, centerWindage: 0.015 },
  inputs: { muzzleVelocity: { kind: "normal", mean: units.fromFeetPerSecond(2650), standardDeviation: 3 } },
  coefficientUncertainties: [
    {
      members: [
        { coefficient: "liftForce", uncertainty: { scale: "relative", profile: 0.05 } },
        { coefficient: "overturningMoment", uncertainty: { scale: "relative", profile: 0.05 } },
      ],
    },
    {
      members: [
        {
          coefficient: "magnusMoment",
          uncertainty: {
            scale: "absolute",
            profile: [
              [0, 0.2],
              [1.1, 0.15],
              [3, 0.1],
            ],
            acrossMach: "independent",
          },
        },
      ],
    },
    {
      members: [
        {
          coefficient: "overturningMoment",
          uncertainty: { scale: "absolute", profile: 3, deviate: { kind: "uniform", low: 0, high: 1 } },
        },
      ],
    },
    {
      members: [
        {
          coefficient: "spinDamping",
          uncertainty: {
            scale: "relative",
            profile: [
              [0, 0.1],
              [3, 0.2],
            ],
            acrossMach: "full",
          },
        },
      ],
    },
  ],
  failedSamples: "count",
};

scenarios.coefficientUncertainty = () => ({
  monteCarlo: monteCarlo(coefficientAnalysis, 48, 7, [0.05, 0.5, 0.95]),
  sensitivities: sensitivities(coefficientAnalysis),
  errorBudget: errorBudget(coefficientAnalysis),
  nominalImpact: nominalImpact(coefficientAnalysis),
});
scenarios.coefficientUncertaintySources = () => ({
  pitchDampingFull: spin73PitchDampingUncertainty("full"),
  pitchDampingIndependent: spin73PitchDampingUncertainty("independent"),
  magnusMomentFull: spin73MagnusMomentUncertainty("full"),
  magnusMomentIndependent: spin73MagnusMomentUncertainty("independent"),
  standardDeviation: standardDeviationFromProbableError(1.5),
});

// Tables that are not the caller's own numbers, as the native program
// forms them (arbitrary curves, not data for any real bullet).
scenarios.coefficientOrigins = () => {
  const lift: CoefficientTable = {
    points: [[0, 1.7], [1, 1.4], [3, 3.0]],
    interpolation: "linear",
    origin: { kind: "borrowed", reference: "Reference A" },
  };
  const drag: CoefficientTable = { points: [[0, 0.25], [1.1, 0.45], [3, 0.3]], interpolation: "linear" };
  const moment: CoefficientTable = {
    points: [[0, 3.0], [0.95, 3.45], [1.2, 3.1], [3, 2.5]],
    interpolation: "linear",
    origin: { kind: "borrowed", reference: "Reference A" },
  };
  const normal = normalForceTable(lift, drag, "linear");
  const moved = transferMomentCoefficient(moment, normal, -0.07, "linear");
  const shiftTerm = shiftUncertainty(normal, 0.03);
  const geometry: Spin73Geometry = {
    referenceDiameter: units.fromInches(0.308),
    totalLength: 4,
    noseLength: 2.25,
    centerOfGravity: 2.4,
    boattailLength: 0.55,
  };
  const spinDamping = spin73CoefficientTable(geometry, "spinDamping", { interpolation: "linear" });
  const magnusForce = spin73CoefficientTable(geometry, "magnusForce", { interpolation: "linear" });
  const shot: Shot = {
    projectile: {
      ...modifiedShot("lieskeReiter").projectile,
      spin: { ...modifiedSpin, liftForce: lift, overturningMoment: moved, spinDamping, magnusForce },
    },
    atmosphere: { kind: "standard" },
    muzzleVelocity: units.fromFeetPerSecond(2650),
    elevation: units.fromMilliradians(9),
    model: { kind: "modifiedPointMass", yawOfRepose: "lieskeReiter" },
  };
  const analysis: UncertaintyAnalysis = {
    shot,
    target: { distance: 400, shape: { kind: "circle", radius: 0.3 }, centerHeight: 2.06, centerWindage: 0.015 },
    inputs: {},
    coefficientUncertainties: [
      { members: [{ coefficient: "overturningMoment", uncertainty: shiftTerm }] },
      { members: [{ coefficient: "liftForce", uncertainty: { scale: "relative", profile: 0.05 } }] },
    ],
    failedSamples: "count",
  };
  return {
    normalForce: normal,
    overturningMoment: moved,
    spinDamping,
    shiftUncertainty: shiftTerm,
    boattailAngle: boattailAngle({
      referenceDiameter: units.fromInches(0.308),
      totalLength: 4,
      noseLength: 2.25,
      headshape: 0.9,
      boundaryLayer: "laminarTurbulent",
      boattailLength: 0.55,
      baseDiameter: 0.78,
    }),
    trajectory: trajectory(shot, yards(100, 5)),
    monteCarlo: monteCarlo(analysis, 32, 11, [0.05, 0.5, 0.95]),
    errorBudget: errorBudget(analysis),
  };
};

// Truing of the lift-to-moment ratio against windages, as the native
// program does it (arbitrary tables; the observations are fixed synthetic
// numbers, not data for any real bullet).
scenarios.truingSpinDrift = () => {
  const lift: CoefficientTable = {
    points: [[0, 1.7], [1, 1.4], [3, 3.0]],
    interpolation: "linear",
    origin: { kind: "borrowed", reference: "Reference A" },
  };
  const drag: CoefficientTable = { points: [[0, 0.25], [1.1, 0.45], [3, 0.3]], interpolation: "linear" };
  const normal = normalForceTable(lift, drag, "linear");
  const spinProperties: SpinProperties = { ...modifiedSpin, liftForce: lift };
  const still: Shot = {
    projectile: { ...modifiedShot("lieskeReiter").projectile, spin: spinProperties },
    atmosphere: { kind: "standard" },
    muzzleVelocity: units.fromFeetPerSecond(2650),
    elevation: units.fromMilliradians(9),
    model: { kind: "modifiedPointMass", yawOfRepose: "lieskeReiter" },
  };
  const shot: Shot = {
    ...still,
    earthRotation: { latitude: units.fromDegrees(47), azimuth: units.fromDegrees(250) },
  };
  const windy: Shot = { ...shot, wind: { kind: "constant", crossrange: 1 } };
  const string = (values: readonly number[]): Observation[] =>
    values.map((value, i) => ({ distance: 100 * (i + 1), kind: "windage", value, uncertainty: 0.002 }));
  const configurations: TruingConfiguration[] = [
    { shot, observations: string([0.0071, 0.0158, 0.0362, 0.0569, 0.0911, 0.1287]) },
    { shot: windy, observations: string([0.0102, 0.0423, 0.0886, 0.1629, 0.2561, 0.3859]) },
  ];
  const settings = {
    liftMomentCorrection: { kind: "liftForceScale" },
    windageOffset: true,
    crosswindUncertainties: [null, 0.05],
  } as const;
  const fit = fitTruing(configurations, settings);
  const corrected = correctedSpinProperties(spinProperties, fit);
  const correctedShot: Shot = { ...still, projectile: { ...still.projectile, spin: corrected } };
  const shiftFit = fitTruing(configurations.slice(0, 1), {
    liftMomentCorrection: { kind: "centerOfGravityShift", normalForce: normal },
    earthRotationRequired: false,
    confidenceLevel: 0.9,
  });
  return {
    precision: expectedTruingPrecision(configurations, settings),
    fit,
    liftForce: corrected.liftForce,
    uncertainties: truedCoefficientUncertainties(fit),
    origins: coefficientOrigins(correctedShot),
    trajectory: trajectory(correctedShot, meters(200, 3)),
    shiftFit,
    overturningMoment: correctedSpinProperties(spinProperties, shiftFit).overturningMoment,
    shiftUncertainties: truedCoefficientUncertainties(shiftFit),
  };
};

describe("agreement with the native build", () => {
  it("says which tables are borrowed and which are estimated", () => {
    const result = scenarios.coefficientOrigins!() as {
      trajectory: TrajectoryPoint[];
      monteCarlo: { coefficientOrigins: unknown };
      errorBudget: { coefficientOrigins: unknown };
      normalForce: CoefficientTable;
      overturningMoment: CoefficientTable;
      spinDamping: CoefficientTable;
    };
    const origins = { borrowed: ["overturningMoment", "liftForce"], estimated: ["spinDamping", "magnusForce"], fitted: [] };
    for (const point of result.trajectory) expect(point.coefficientOrigins).toEqual(origins);
    expect(result.monteCarlo.coefficientOrigins).toEqual(origins);
    expect(result.errorBudget.coefficientOrigins).toEqual(origins);
    // The strongest origin of the inputs.
    expect(result.normalForce.origin).toEqual({ kind: "borrowed", reference: "Reference A" });
    expect(result.overturningMoment.origin).toEqual({ kind: "borrowed", reference: "Reference A" });
    expect(result.spinDamping.origin).toEqual({ kind: "estimated", method: "spin73" });
    const d = 0.00782;
    const ogival: Moore72Geometry = {
      kind: "profile",
      profile: {
        start: { x: 0, radius: 0.09 * d },
        segments: [
          { kind: "arc", x: 2.16 * d, radius: 0.5 * d, arcRadius: 7 * d, curvature: "convex" },
          { kind: "line", x: 3.45 * d, radius: 0.5 * d },
          { kind: "line", x: 4.19 * d, radius: 0.3762 * d },
        ],
      },
      centerOfGravity: 2.39 * d,
    };
    expect(moore72CoefficientTable(ogival, "overturningMoment").origin).toEqual({
      kind: "estimated",
      method: "moore72",
    });
    // Tables of the caller's own: both lists empty, on every result.
    for (const point of trajectory(modifiedShot("classical"), [100])) {
      expect(point.coefficientOrigins).toEqual({ borrowed: [], estimated: [], fitted: [] });
    }
    for (const point of trajectory(rifle, [100])) {
      expect(point.coefficientOrigins).toEqual({ borrowed: [], estimated: [], fitted: [] });
    }
    expect(errorBudget(coefficientAnalysis).coefficientOrigins).toEqual({ borrowed: [], estimated: [], fitted: [] });
  });

  it("covers every scenario of the native reference", () => {
    expect(Object.keys(scenarios).sort()).toEqual(Object.keys(reference).sort());
  });

  for (const name of Object.keys(scenarios)) {
    it(`reproduces ${name} to 1e-12`, () => {
      const expected = reference[name];
      expect(expected, `native reference has no ${name}`).toBeDefined();
      const stats: Comparison = { numbers: 0 };
      const failures: string[] = [];
      compare(name, scenarios[name]?.(), expected as Json, stats, failures);
      expect(failures).toEqual([]);
      if (typeof expected !== "string") expect(stats.numbers).toBeGreaterThan(0);
    });
  }

  it("counts failed samples and flags in the coefficient scenario", () => {
    // The agreement above is of a run in which samples did fail and were
    // flagged, with the same sample numbers as the native build.
    const result = monteCarlo(coefficientAnalysis, 48, 7);
    expect(result.failures.length).toBeGreaterThan(0);
    expect(result.stabilityFlags.length).toBeGreaterThan(0);
    // Both criteria can be formed with this spin description.
    expect(result.gyroscopicallyUnstableSamples).toBe(0);
    expect(result.dynamicallyUnstableSamples).toBe(result.stabilityFlags.length);
    expect(result.hitProbability.hits).toBeGreaterThan(0);
    expect(result.impacts.length + result.failures.length).toBe(48);
  });
});
