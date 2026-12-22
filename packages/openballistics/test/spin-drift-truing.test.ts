// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Truing of the ratio of the lift force to the overturning moment
// coefficient against windages, through the package. Expected values are
// the synthetic truth from which the noise-free observations are made
// (a table multiplied by a known factor, a known zero offset), and the
// statements of the API: which fits are refused, and that a corrected
// table keeps its origin and is marked fitted in addition. All tables are
// arbitrary constants, not data for any real bullet.

import { beforeAll, describe, expect, it } from "vitest";
import {
  type CoefficientTable,
  InvalidInputError,
  type Observation,
  type Shot,
  type SpinProperties,
  type TruingSettings,
  coefficientOrigins,
  correctedSpinProperties,
  errorBudget,
  expectedTruingPrecision,
  fitTruing,
  init,
  monteCarlo,
  normalForceTable,
  trajectory,
  truedCoefficientUncertainties,
  units,
} from "../src/index.js";

beforeAll(() => init());

const constant = (value: number): CoefficientTable => ({
  points: [
    [0, value],
    [5, value],
  ],
  interpolation: "linear",
});

const borrowedLift: CoefficientTable = { ...constant(2.0), origin: { kind: "borrowed", reference: "Reference A" } };

const spin: SpinProperties = {
  mass: units.fromGrains(168),
  diameter: units.fromInches(0.308),
  axialMomentOfInertia: units.fromPoundSquareInches(0.000247),
  transverseMomentOfInertia: units.fromPoundSquareInches(0.001838),
  twist: { length: units.fromInches(12), direction: "right" },
  spinDamping: constant(-0.012),
  liftForce: borrowedLift,
  overturningMoment: constant(3.0),
  magnusForce: constant(-0.3),
  magnusMoment: constant(-0.5),
};

const shotWith = (properties: SpinProperties, windage = 0): Shot => ({
  projectile: {
    drag: { kind: "constant", dragCoefficient: 0.3 },
    mass: units.fromGrains(168),
    diameter: units.fromInches(0.308),
    formFactor: 1,
    spin: properties,
  },
  atmosphere: { kind: "standard" },
  muzzleVelocity: 800,
  elevation: units.fromMilliradians(4),
  windage,
  model: { kind: "modifiedPointMass", yawOfRepose: "lieskeReiter" },
  earthRotation: { latitude: units.fromDegrees(45), azimuth: units.fromDegrees(90) },
});

const scaled = (table: CoefficientTable, factor: number): CoefficientTable => ({
  ...table,
  points: table.points.map(([mach, value]) => [mach, factor * value] as const),
});

const ranges = [100, 200, 300, 400, 500, 600];

const windages = (shot: Shot, uncertainty: number, distances = ranges): Observation[] =>
  trajectory(shot, distances).map((row) => ({
    distance: row.range,
    kind: "windage",
    value: row.windage,
    uncertainty,
  }));

const shot = shotWith(spin);
const liftScale: TruingSettings = { liftMomentCorrection: { kind: "liftForceScale" } };

describe("truing the lift-to-moment ratio", () => {
  it("recovers a known factor and zero offset from noise-free windages", () => {
    const truth = shotWith({ ...spin, liftForce: scaled(borrowedLift, 1.2) }, 5e-5);
    const fit = fitTruing([{ shot, observations: windages(truth, 1e-3) }], { ...liftScale, windageOffset: true });
    expect(fit.parameters).toEqual([{ kind: "liftForceScale" }, { kind: "windageOffset" }]);
    expect(fit.liftMomentCorrection).toEqual({ kind: "liftForceScale" });
    expect(fit.priorResiduals).toEqual([]);
    expect(Math.abs(fit.estimates[0]!.value - 1.2)).toBeLessThan(1e-6);
    expect(Math.abs(fit.estimates[1]!.value - 5e-5)).toBeLessThan(1e-9);
    expect(fit.chiSquared).toBeLessThan(1e-9);
  });

  it("recovers the factor with each carrier", () => {
    // The truth has the overturning moment table multiplied by 1.25; with
    // constant tables that is the shift Δ with 3 + 2.5 Δ = 3.75.
    const truth = shotWith({ ...spin, overturningMoment: scaled(constant(3.0), 1.25) });
    const observations = windages(truth, 1e-3);
    const moment = fitTruing([{ shot, observations }], { liftMomentCorrection: { kind: "overturningMomentScale" } });
    expect(moment.parameters).toEqual([{ kind: "overturningMomentScale" }]);
    expect(Math.abs(moment.estimates[0]!.value - 1.25)).toBeLessThan(1e-6);
    const normalForce = constant(2.5);
    const shift = fitTruing([{ shot, observations }], {
      liftMomentCorrection: { kind: "centerOfGravityShift", normalForce },
    });
    expect(shift.parameters).toEqual([{ kind: "centerOfGravityShift" }]);
    expect(shift.liftMomentCorrection).toEqual({ kind: "centerOfGravityShift", normalForce });
    expect(Math.abs(shift.estimates[0]!.value - 0.3)).toBeLessThan(1e-6);
  });

  it("fits a crosswind of stated uncertainty and reports its residual", () => {
    const truth = { ...shotWith({ ...spin, liftForce: scaled(borrowedLift, 1.2) }), wind: { kind: "constant", crossrange: 0.01 } } as const;
    const settings: TruingSettings = { ...liftScale, crosswindUncertainties: [0.02] };
    const fit = fitTruing([{ shot, observations: windages(truth, 1e-4) }], settings);
    expect(fit.parameters).toEqual([{ kind: "liftForceScale" }, { kind: "crosswind", configuration: 0 }]);
    const crosswind = fit.estimates[1]!;
    // The residual of the observation "0 ± 0.02 m/s" of the crosswind.
    expect(fit.priorResiduals).toHaveLength(1);
    expect(Math.abs(fit.priorResiduals[0]! - (0 - crosswind.value) / 0.02)).toBeLessThan(1e-12);
    // Its interval contains the truth of each.
    expect(fit.estimates[0]!.lower).toBeLessThan(1.2);
    expect(fit.estimates[0]!.upper).toBeGreaterThan(1.2);
    expect(crosswind.lower).toBeLessThan(0.01);
    expect(crosswind.upper).toBeGreaterThan(0.01);
  });

  it("gives beforehand the standard errors of a fit of exact data", () => {
    const configurations = [{ shot, observations: windages(shot, 2e-3) }];
    const settings: TruingSettings = { ...liftScale, windageOffset: true };
    const precision = expectedTruingPrecision(configurations, settings);
    const fit = fitTruing(configurations, settings);
    expect(precision.parameters).toEqual(fit.parameters);
    fit.estimates.forEach((estimate, i) => {
      expect(Math.abs(precision.standardErrors[i]! / estimate.standardError - 1)).toBeLessThan(1e-9);
    });
    // The values of the observations do not count.
    const zeros = configurations.map((c) => ({ ...c, observations: c.observations.map((o) => ({ ...o, value: 0 })) }));
    expect(expectedTruingPrecision(zeros, settings)).toEqual(precision);
  });

  it("refuses what the observations cannot determine", () => {
    const refused = (f: () => unknown, kind: string): void => {
      let thrown: unknown;
      try {
        f();
      } catch (error) {
        thrown = error;
      }
      expect(thrown).toBeInstanceOf(InvalidInputError);
      expect((thrown as InvalidInputError).kind).toBe(kind);
    };
    // A correction and a zero offset from windages at one distance: both
    // move that windage, and nothing separates them.
    const twice = [...windages(shot, 1e-3, [500]), ...windages(shot, 1e-3, [500])];
    refused(
      () => fitTruing([{ shot, observations: twice }], { ...liftScale, windageOffset: true }),
      "ParametersNotIdentifiable",
    );
    refused(
      () => expectedTruingPrecision([{ shot, observations: twice }], { ...liftScale, windageOffset: true }),
      "ParametersNotIdentifiable",
    );
    // An interval of the factor that reaches zero: windages good to 1 m.
    refused(() => fitTruing([{ shot, observations: windages(shot, 1) }], liftScale), "ParametersNotIdentifiable");
    // Earth rotation is required unless the caller says otherwise.
    const { earthRotation: _, ...flat } = shot;
    const observations = windages(flat, 1e-3);
    refused(() => fitTruing([{ shot: flat, observations }], liftScale), "InvalidParameter");
    const allowed = fitTruing([{ shot: flat, observations }], { ...liftScale, earthRotationRequired: false });
    expect(Math.abs(allowed.estimates[0]!.value - 1)).toBeLessThan(1e-6);
    // A crosswind uncertainty must be positive.
    refused(
      () => fitTruing([{ shot, observations: windages(shot, 1e-3) }], { ...liftScale, crosswindUncertainties: [0] }),
      "InvalidParameter",
    );
    // A result without a correction has no corrected table.
    const drop = trajectory(shot, [300]).map((row) => ({
      distance: row.range,
      kind: "height" as const,
      value: row.heightAboveLineOfSight,
      uncertainty: 0.01,
    }));
    const plain = fitTruing([{ shot, observations: drop }], { muzzleVelocity: true });
    refused(() => correctedSpinProperties(spin, plain), "InvalidInput");
    refused(() => truedCoefficientUncertainties(plain), "InvalidInput");
  });

  it("names the Mach number of a value that stops a shift and is not flown", () => {
    // The overturning moment is 3 up to Mach 4 and 0.2 at Mach 5; the shot
    // flies below Mach 2.4. The truth has the moment divided by 1.25 over
    // the flight (2.4 = 3 + 2.5 Δ, Δ = -0.24), but the value at Mach 5 is
    // zero at Δ = -0.08 already.
    const far: CoefficientTable = {
      points: [
        [0, 3.0],
        [4, 3.0],
        [5, 0.2],
      ],
      interpolation: "linear",
    };
    const model = shotWith({ ...spin, overturningMoment: far });
    const truth = shotWith({ ...spin, overturningMoment: constant(2.4) });
    const observations = windages(truth, 1e-3);
    let thrown: unknown;
    try {
      fitTruing([{ shot: model, observations }], {
        liftMomentCorrection: { kind: "centerOfGravityShift", normalForce: constant(2.5) },
      });
    } catch (error) {
      thrown = error;
    }
    expect(thrown).toBeInstanceOf(InvalidInputError);
    const details = (thrown as InvalidInputError).details;
    expect(details).toEqual({
      kind: "CorrectionLimitedByTable",
      parameter: "centre of gravity shift",
      index: 0,
      mach: 5,
      interval: false,
    });
    expect((thrown as InvalidInputError).message).toContain("over the whole table");
    // The table that ends at Mach 4 is the same over the flight and
    // carries the shift.
    const shorter = shotWith({ ...spin, overturningMoment: { ...far, points: far.points.slice(0, 2) } });
    const fit = fitTruing([{ shot: shorter, observations }], {
      liftMomentCorrection: { kind: "centerOfGravityShift", normalForce: constant(2.5) },
    });
    expect(Math.abs(fit.estimates[0]!.value + 0.24)).toBeLessThan(1e-6);
  });

  it("says when it is the interval of a shift that reaches a value that is not flown", () => {
    // The overturning moment is 3 but for 0.1 at Mach 4, which a shift of
    // -0.04 calibres takes to zero; the shot flies below Mach 2.4. The
    // truth has 1.02 times the lift force. On the table that ends at
    // Mach 3 the fit succeeds, and the lower end of its interval is below
    // -0.04: on the full table that end reaches the value at Mach 4.
    const points: [number, number][] = [
      [0, 3.0],
      [3, 3.0],
      [4, 0.1],
      [5, 3.0],
    ];
    const settings: TruingSettings = {
      liftMomentCorrection: { kind: "centerOfGravityShift", normalForce: constant(2.5) },
    };
    const truth = shotWith({ ...spin, liftForce: scaled(borrowedLift, 1.02) });
    const observations = windages(truth, 1e-3);
    const shorter = shotWith({ ...spin, overturningMoment: { points: points.slice(0, 2), interpolation: "linear" } });
    const free = fitTruing([{ shot: shorter, observations }], settings).estimates[0]!;
    expect(free.lower).toBeLessThan(-0.04);
    expect(free.lower).toBeGreaterThan(-1);
    expect(free.value).toBeGreaterThan(-0.04);
    const full = shotWith({ ...spin, overturningMoment: { points, interpolation: "linear" } });
    let thrown: unknown;
    try {
      fitTruing([{ shot: full, observations }], settings);
    } catch (error) {
      thrown = error;
    }
    expect(thrown).toBeInstanceOf(InvalidInputError);
    expect((thrown as InvalidInputError).details).toEqual({
      kind: "CorrectionLimitedByTable",
      parameter: "centre of gravity shift",
      index: 0,
      mach: 4,
      interval: true,
    });
    expect((thrown as InvalidInputError).message).toContain("an end of the confidence interval");
  });

  it("does not apply a correction outside its domain", () => {
    // A result that was stored and altered, or built by hand: a scale
    // factor must be finite and positive, and a shift must leave the
    // overturning moment its sign (3 + 2.5 Δ > 0 for these tables).
    const truth = shotWith({ ...spin, liftForce: scaled(borrowedLift, 1.2) });
    const observations = windages(truth, 1e-3);
    const withValue = (fit: ReturnType<typeof fitTruing>, value: number): ReturnType<typeof fitTruing> => ({
      ...fit,
      estimates: [{ ...fit.estimates[0]!, value }, ...fit.estimates.slice(1)],
    });
    const invalid = (fit: ReturnType<typeof fitTruing>, value: number): void => {
      let thrown: unknown;
      try {
        correctedSpinProperties(spin, withValue(fit, value));
      } catch (error) {
        thrown = error;
      }
      expect(thrown, `value ${value}`).toBeInstanceOf(InvalidInputError);
      expect((thrown as InvalidInputError).kind).toBe("InvalidParameter");
      expect((thrown as Error).message).toContain("expected");
    };
    const lift = fitTruing([{ shot, observations }], liftScale);
    const moment = fitTruing([{ shot, observations }], {
      liftMomentCorrection: { kind: "overturningMomentScale" },
      earthRotationRequired: false,
    });
    const shift = fitTruing([{ shot, observations }], {
      liftMomentCorrection: { kind: "centerOfGravityShift", normalForce: constant(2.5) },
      earthRotationRequired: false,
    });
    for (const fit of [lift, moment]) {
      for (const value of [0, -1, -1e-300]) invalid(fit, value);
      expect(correctedSpinProperties(spin, withValue(fit, 0.5))).toBeDefined();
    }
    for (const value of [-1.2, -2, -1e6]) invalid(shift, value);
    const shifted = correctedSpinProperties(spin, withValue(shift, -1));
    expect(shifted.overturningMoment!.points.map(([, value]) => value)).toEqual([0.5, 0.5]);
    expect(shifted.overturningMoment!.fitted).toBe(true);
  });

  it("keeps the origin of a corrected table and marks it fitted", () => {
    const truth = shotWith({ ...spin, liftForce: scaled(borrowedLift, 1.2) });
    const fit = fitTruing([{ shot, observations: windages(truth, 1e-3) }], liftScale);
    const factor = fit.estimates[0]!.value;
    const corrected = correctedSpinProperties(spin, fit);
    expect(corrected.liftForce).toEqual({
      // One multiplication per value: the correctly rounded product.
      points: borrowedLift.points.map(([mach, value]) => [mach, value * factor]),
      interpolation: "linear",
      origin: { kind: "borrowed", reference: "Reference A" },
      fitted: true,
    });
    // Everything else is returned as it is.
    expect({ ...corrected, liftForce: borrowedLift }).toEqual(spin);
    const correctedShot = shotWith(corrected);
    const record = { borrowed: ["liftForce"], estimated: [], fitted: ["liftForce"] };
    expect(coefficientOrigins(correctedShot)).toEqual(record);
    for (const row of trajectory(correctedShot, [300, 600])) expect(row.coefficientOrigins).toEqual(record);
    // The corrected shot reproduces the observations.
    trajectory(correctedShot, ranges).forEach((row, i) => {
      expect(Math.abs(row.windage - trajectory(truth, ranges)[i]!.windage)).toBeLessThan(1e-8);
    });
    // The fit's uncertainty, on the carrier, as a term of an analysis.
    const terms = truedCoefficientUncertainties(fit);
    expect(terms).toEqual([
      {
        members: [
          {
            coefficient: "liftForce",
            uncertainty: {
              scale: "relative",
              profile: fit.estimates[0]!.standardError / factor,
              acrossMach: "full",
              deviate: { kind: "normal" },
            },
          },
        ],
      },
    ]);
    const analysis = {
      shot: correctedShot,
      target: { distance: 600, shape: { kind: "circle", radius: 1 } },
      inputs: {},
      coefficientUncertainties: terms,
    } as const;
    expect(monteCarlo(analysis, 8, 1).coefficientOrigins).toEqual(record);
    expect(errorBudget(analysis).coefficientOrigins).toEqual(record);
    // A given table that is corrected is listed as fitted only.
    const given = { ...spin, liftForce: constant(2.0) };
    const givenFit = fitTruing([{ shot: shotWith(given), observations: windages(truth, 1e-3) }], liftScale);
    const givenCorrected = correctedSpinProperties(given, givenFit);
    expect(givenCorrected.liftForce?.origin).toBeUndefined();
    expect(givenCorrected.liftForce?.fitted).toBe(true);
    expect(coefficientOrigins(shotWith(givenCorrected))).toEqual({ borrowed: [], estimated: [], fitted: ["liftForce"] });
  });

  it("reads a table without the mark as not fitted", () => {
    // Input written before the mark existed has no `fitted` key.
    expect(coefficientOrigins(shot)).toEqual({ borrowed: ["liftForce"], estimated: [], fitted: [] });
    const unmarked = shotWith({ ...spin, liftForce: { ...borrowedLift, fitted: false } });
    expect(coefficientOrigins(unmarked)).toEqual({ borrowed: ["liftForce"], estimated: [], fitted: [] });
    // The mark passes through the functions that form a table from two.
    const marked = { ...borrowedLift, fitted: true };
    expect(normalForceTable(marked, constant(0.3), "linear").fitted).toBe(true);
    expect(normalForceTable(borrowedLift, constant(0.3), "linear").fitted).toBeUndefined();
  });
});
