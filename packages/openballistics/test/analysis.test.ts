// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Truing and uncertainty analysis through the package: recovery of a known
// truth from noise-free synthetic observations, reproducibility of seeded
// Monte Carlo runs, a closed-form sensitivity, and the mapping of errors.
// Expected values are the synthetic truth or closed forms (vacuum: the drop
// at range R is g R²/(2V²), so dy/dV = g R²/V³).

import { beforeAll, describe, expect, it } from "vitest";
import {
  type CoefficientTerm,
  ConvergenceError,
  InvalidInputError,
  type Observation,
  OpenBallisticsError,
  OutOfRangeError,
  type Shot,
  type UncertaintyAnalysis,
  errorBudget,
  fitTruing,
  init,
  monteCarlo,
  nominalImpact,
  sensitivities,
  spin73MagnusMomentUncertainty,
  spin73PitchDampingUncertainty,
  standardDeviationFromProbableError,
  trajectory,
  units,
} from "../src/index.js";

beforeAll(() => init());

const relative = (actual: number, expected: number): number => Math.abs(actual - expected) / Math.abs(expected);

const shot: Shot = {
  projectile: { drag: { kind: "constant", dragCoefficient: 0.3 }, ballisticCoefficient: { value: 300 } },
  atmosphere: { kind: "standard" },
  muzzleVelocity: 800,
  sightHeight: 0.04,
  elevation: units.fromMilliradians(2),
};

describe("truing", () => {
  const truth: Shot = {
    ...shot,
    muzzleVelocity: 812,
    projectile: { drag: { kind: "constant", dragCoefficient: 0.3 }, ballisticCoefficient: { value: 300 * 0.96 } },
  };
  const ranges = [100, 200, 300, 400];
  // Computed on first use, after init().
  const observe = (): Observation[] => [
    ...trajectory(truth, ranges).map((p) => ({
      distance: p.range,
      kind: "height" as const,
      value: p.heightAboveLineOfSight,
      uncertainty: 0.005,
    })),
    { distance: 0, kind: "velocity", value: 812, uncertainty: 1 },
  ];

  it("recovers a known muzzle velocity and ballistic-coefficient scale", () => {
    const observations = observe();
    const fit = fitTruing([{ shot, observations }], { muzzleVelocity: true, ballisticCoefficientScale: true });
    expect(fit.parameters).toEqual([{ kind: "muzzleVelocity" }, { kind: "ballisticCoefficientScale" }]);
    // The truth's trajectory uses the shot's default integrator (relative
    // tolerance 1e-10), the fit a tighter one: agreement to 1e-7.
    expect(relative(fit.estimates[0]?.value ?? Number.NaN, 812)).toBeLessThan(1e-7);
    expect(relative(fit.estimates[1]?.value ?? Number.NaN, 0.96)).toBeLessThan(1e-7);
    expect(fit.degreesOfFreedom).toBe(3);
    const v = fit.estimates[0];
    expect(v && v.lower < v.value && v.value < v.upper).toBe(true);
  });

  it("refuses parameters the observations cannot determine", () => {
    const one = observe().slice(0, 1);
    let thrown: unknown;
    try {
      fitTruing([{ shot, observations: one }], { muzzleVelocity: true, ballisticCoefficientScale: true });
    } catch (e) {
      thrown = e;
    }
    expect(thrown).toBeInstanceOf(InvalidInputError);
    expect((thrown as InvalidInputError).kind).toBe("ParametersNotIdentifiable");
  });

  it("reports a fit that cannot converge in the allowed iterations", () => {
    const observations = observe();
    expect(() =>
      fitTruing([{ shot, observations }], { muzzleVelocity: true, ballisticCoefficientScale: true, maxIterations: 1 }),
    ).toThrow(ConvergenceError);
  });

  it("reports drag-correction knots that do not span the flight", () => {
    let thrown: unknown;
    try {
      fitTruing([{ shot, observations: observe() }], { muzzleVelocity: true, dragCorrectionKnots: [1.0, 1.5] });
    } catch (e) {
      thrown = e;
    }
    expect(thrown).toBeInstanceOf(OutOfRangeError);
    expect((thrown as OutOfRangeError).kind).toBe("DragCorrectionOutOfRange");
  });

  it("rejects unknown fields", () => {
    const observations = observe();
    expect(() => fitTruing([{ shot, observations }], { muzzleVelocity: true, bogus: 1 } as never)).toThrow(
      InvalidInputError,
    );
  });
});

describe("uncertainty analysis", () => {
  const vacuum: Shot = {
    projectile: { drag: { kind: "constant", dragCoefficient: 0 }, ballisticCoefficient: { value: 300 } },
    atmosphere: { kind: "standard" },
    muzzleVelocity: 800,
  };
  const analysis: UncertaintyAnalysis = {
    shot: vacuum,
    target: { distance: 300, shape: { kind: "circle", radius: 1 } },
    inputs: {
      muzzleVelocity: { kind: "normal", mean: 800, standardDeviation: 10 },
      windage: { kind: "normal", mean: 0, standardDeviation: 1e-3 },
    },
  };

  it("gives the same results for the same seed", () => {
    const a = monteCarlo(analysis, 20, 1234);
    const b = monteCarlo(analysis, 20, 1234);
    expect(a).toEqual(b);
    expect(monteCarlo(analysis, 20, 1235)).not.toEqual(a);
    expect(a.impacts).toHaveLength(20);
    expect(a.hitProbability.samples).toBe(20);
  });

  it("matches the closed-form sensitivity in a vacuum", () => {
    const g = units.STANDARD_GRAVITY;
    const [v] = sensitivities(analysis);
    expect(v?.input).toBe("muzzleVelocity");
    // 10 m/s of muzzle velocity moves the impact by 10 g R²/V³.
    expect(relative(v?.heightPerStandardDeviation ?? Number.NaN, (10 * g * 300 * 300) / 800 ** 3)).toBeLessThan(1e-6);
    expect(relative(v?.heightElasticity ?? Number.NaN, -2)).toBeLessThan(1e-6);
    const impact = nominalImpact(analysis);
    expect(relative(impact.height, (-g * 300 * 300) / (2 * 800 * 800))).toBeLessThan(1e-9);
    const budget = errorBudget(analysis);
    expect(budget.contributions).toHaveLength(2);
  });

  it("rejects an invalid seed", () => {
    expect(() => monteCarlo(analysis, 10, 1.5)).toThrow(InvalidInputError);
    expect(() => monteCarlo(analysis, 10, -1)).toThrow(InvalidInputError);
  });
});

describe("uncertain coefficient tables", () => {
  // No drag, horizontal fire, constant coefficients: the modified
  // point-mass model with the classical yaw of repose then has the windage
  // z = [x/(1 + x²)] g R²/(2V²) with x = (I_x/m d²)(C_Lα/C_Mα)(2π d/ℓ), ℓ
  // the twist length (R. L. McCoy, Modern Exterior Ballistics, §9.7, (9.57)
  // and (9.59) with constant spin and speed), up to (g R/V²)².
  const mass = units.fromGrains(168);
  const diameter = units.fromInches(0.308);
  const axial = units.fromPoundSquareInches(0.000247);
  const twist = units.fromInches(12);
  const constant = (value: number) => ({ points: [[0, value], [5, value]] as const, interpolation: "linear" as const });
  const spinShot = (overturningMoment: number): Shot => ({
    projectile: {
      drag: { kind: "constant", dragCoefficient: 0 },
      ballisticCoefficient: { value: 300 },
      spin: {
        mass,
        diameter,
        axialMomentOfInertia: axial,
        transverseMomentOfInertia: units.fromPoundSquareInches(0.001838),
        twist: { length: twist, direction: "right" },
        spinDamping: constant(0),
        liftForce: constant(2),
        overturningMoment: constant(overturningMoment),
      },
    },
    atmosphere: { kind: "standard" },
    muzzleVelocity: 800,
    model: { kind: "modifiedPointMass", yawOfRepose: "classical" },
    integrator: {
      kind: "adaptive",
      relativeTolerance: 1e-13,
      positionTolerance: 1e-12,
      velocityTolerance: 1e-12,
      spinTolerance: 1e-12,
    },
  });
  const range = 300;
  const drop = (units.STANDARD_GRAVITY * range * range) / (2 * 800 * 800);
  const h0 = (axial / (mass * diameter * diameter)) * (2 / 3) * ((2 * Math.PI * diameter) / twist);
  const lift = (profile: number): CoefficientTerm => ({
    members: [{ coefficient: "liftForce", uncertainty: { scale: "relative", profile } }],
  });
  const analysis = (terms: readonly CoefficientTerm[], overturningMoment = 3): UncertaintyAnalysis => ({
    shot: spinShot(overturningMoment),
    target: { distance: range, shape: { kind: "circle", radius: 10 } },
    coefficientUncertainties: terms,
  });

  it("gives the closed-form sensitivity to a lift scale, with the shape of a term row", () => {
    const rows = sensitivities(analysis([lift(0.05)]));
    expect(rows).toHaveLength(1);
    const row = rows[0]!;
    expect(row.input).toBe("coefficientTerm");
    expect(row.term).toBe(0);
    expect(row.knot).toBeUndefined();
    expect(row.mach).toBeUndefined();
    expect(row.coefficients).toEqual(["liftForce"]);
    expect(row.mean).toBe(0);
    expect(row.standardDeviation).toBe(1);
    // ∂z/∂u = 0.05 h₀ (1 − h₀²)/(1 + h₀²)² D.
    const expected = (0.05 * h0 * (1 - h0 * h0) * drop) / (1 + h0 * h0) ** 2;
    expect(relative(row.windagePerStandardDeviation, expected)).toBeLessThan(3e-5);
    expect(row.windageDifferenceCheck).toBeGreaterThanOrEqual(0);
    expect(row.windageDifferenceCheck).toBeLessThan(1e-4 * expected);
    expect(typeof row.heightDifferenceCheck).toBe("number");
    const impact = nominalImpact(analysis([lift(0.05)]));
    expect(relative(impact.windage, (h0 / (1 + h0 * h0)) * drop)).toBeLessThan(3e-5);
    const budget = errorBudget(analysis([lift(0.05)]));
    expect(budget.contributions).toHaveLength(1);
    expect(budget.contributions[0]?.input).toBe("coefficientTerm");
    expect(budget.contributions[0]?.term).toBe(0);
    expect(budget.contributions[0]?.coefficients).toEqual(["liftForce"]);
  });

  it("leaves the path unchanged under a factor common to lift and overturning moment", () => {
    // The path depends on C_Lα/C_Mα only.
    const shared: CoefficientTerm = {
      members: [
        { coefficient: "liftForce", uncertainty: { scale: "relative", profile: 0.08 } },
        { coefficient: "overturningMoment", uncertainty: { scale: "relative", profile: 0.08 } },
      ],
    };
    const [row] = sensitivities(analysis([shared]));
    expect(row?.coefficients).toEqual(["liftForce", "overturningMoment"]);
    expect(Math.abs(row?.windagePerStandardDeviation ?? Number.NaN)).toBeLessThan(1e-9);
    const result = monteCarlo(analysis([shared]), 20, 5);
    const nominal = nominalImpact(analysis([shared]));
    for (const impact of result.impacts) expect(relative(impact.windage, nominal.windage)).toBeLessThan(1e-9);
  });

  it("gives one row per knot of an independent term, with the knot's Mach number", () => {
    const term: CoefficientTerm = {
      members: [
        {
          coefficient: "liftForce",
          uncertainty: { scale: "relative", profile: [[0, 0.05], [5, 0.05]], acrossMach: "independent" },
        },
      ],
    };
    const rows = sensitivities(analysis([term]));
    expect(rows.map((r) => [r.term, r.knot, r.mach])).toEqual([
      [0, 0, 0],
      [0, 1, 5],
    ]);
    // The weights of the two knots at the flight Mach number add to one:
    // the two rows add to the fully correlated sensitivity.
    const full = (0.05 * h0 * (1 - h0 * h0) * drop) / (1 + h0 * h0) ** 2;
    const sum = rows.reduce((total, r) => total + r.windagePerStandardDeviation, 0);
    expect(relative(sum, full)).toBeLessThan(1e-4);
    expect(errorBudget(analysis([term])).contributions).toHaveLength(1);
  });

  it("reproduces a seeded run and reports the new fields", () => {
    const a = monteCarlo(analysis([lift(0.05)]), 30, 99, [0.5]);
    expect(monteCarlo(analysis([lift(0.05)]), 30, 99, [0.5])).toEqual(a);
    expect(monteCarlo(analysis([lift(0.05)]), 30, 100, [0.5])).not.toEqual(a);
    expect(a.samples).toBe(30);
    expect(a.impacts).toHaveLength(30);
    expect(a.failures).toEqual([]);
    expect(a.sampleIndices).toEqual([]);
    expect(a.stabilityFlags).toEqual([]);
    // The gyroscopic criterion was formed in every sample and never
    // failed; the dynamic one cannot be formed without pitch damping and
    // Magnus moment tables: not evaluated, which is not a count of zero.
    expect(a.gyroscopicallyUnstableSamples).toBe(0);
    expect(a.dynamicallyUnstableSamples).toBeUndefined();
    expect("dynamicallyUnstableSamples" in a).toBe(false);
    // Without coefficient terms neither is evaluated.
    const plain = monteCarlo(analysis([]), 10, 99);
    expect(plain.gyroscopicallyUnstableSamples).toBeUndefined();
    expect(plain.dynamicallyUnstableSamples).toBeUndefined();
    expect(plain.samples).toBe(plain.hitProbability.samples);
    expect(a.hitProbability.failed).toBe(0);
    expect(a.failureFraction.estimate).toBe(0);
    expect(a.failureFraction.clopperPearson[0]).toBe(0);
  });

  it("counts gyroscopically unstable samples or stops at the first, as asked", () => {
    // S_g = I_x² p²/(2 ρ I_y S d V² C_Mα) (McCoy (10.85)) is 1.49 for
    // C_Mα = 3 here, so C_Mα = 4.3 gives S_g near 1.04, and a relative
    // uncertainty of 10 % takes S_g to 1 or below in the samples whose
    // factor exceeds about 1.04 (about a third of them).
    const term: CoefficientTerm = {
      members: [{ coefficient: "overturningMoment", uncertainty: { scale: "relative", profile: 0.1 } }],
    };
    const counted = monteCarlo({ ...analysis([term], 4.3), failedSamples: "count" }, 60, 3);
    expect(counted.failures.length).toBeGreaterThan(5);
    expect(counted.failures.length).toBeLessThan(55);
    expect(counted.failures.every((f) => f.kind === "gyroscopicallyUnstable")).toBe(true);
    expect(counted.impacts.length + counted.failures.length).toBe(60);
    expect(counted.sampleIndices).toHaveLength(counted.impacts.length);
    expect(counted.hitProbability.failed).toBe(counted.failures.length);
    expect(counted.hitProbability.estimate).toBe(counted.impacts.length / 60);
    expect(counted.failureFraction.estimate).toBe(counted.failures.length / 60);
    const failed = new Set(counted.failures.map((f) => f.index));
    expect(counted.sampleIndices.every((i) => !failed.has(i))).toBe(true);
    let error: unknown;
    try {
      monteCarlo(analysis([term], 4.3), 60, 3);
    } catch (e) {
      error = e;
    }
    expect(error).toBeInstanceOf(OutOfRangeError);
    expect((error as OpenBallisticsError).kind).toBe("GyroscopicallyUnstable");
  });

  it("maps a perturbed table that cannot be built to an out-of-range error", () => {
    // 1e308 per unit deviate on a table of zeros: not finite for a deviate
    // beyond 1.797…, which 200 normal deviates contain with a probability
    // of 1 − 0.928²⁰⁰ (all but 3e-7).
    const term: CoefficientTerm = {
      members: [{ coefficient: "spinDamping", uncertainty: { scale: "absolute", profile: 1e308 } }],
    };
    let error: unknown;
    try {
      monteCarlo(analysis([term]), 200, 11);
    } catch (e) {
      error = e;
    }
    expect(error).toBeInstanceOf(OutOfRangeError);
    const details = error as OpenBallisticsError;
    expect(details.kind).toBe("CoefficientPerturbationInvalid");
    expect(details.details).toMatchObject({ mach: 0, nominal: 0 });
  });

  it("rejects invalid terms as invalid input", () => {
    const bad = (uncertainty: CoefficientTerm["members"][number]["uncertainty"], coefficient = "liftForce" as const) =>
      () => nominalImpact(analysis([{ members: [{ coefficient, uncertainty }] }]));
    // A constant of zero, knots without a correlation, knots that do not
    // span the table (nodes at Mach 0 and 5), an independent constant, an
    // empty uniform interval.
    expect(bad({ scale: "relative", profile: 0 })).toThrow(InvalidInputError);
    expect(bad({ scale: "relative", profile: [[0, 0.1], [5, 0.1]] })).toThrow(InvalidInputError);
    expect(bad({ scale: "relative", profile: [[0.8, 0.1], [5, 0.1]], acrossMach: "full" })).toThrow(InvalidInputError);
    expect(bad({ scale: "relative", profile: 0.1, acrossMach: "independent" })).toThrow(InvalidInputError);
    expect(bad({ scale: "relative", profile: 0.1, deviate: { kind: "uniform", low: 1, high: 1 } })).toThrow(
      InvalidInputError,
    );
    // Finite bounds whose difference is not (3.4e308).
    expect(
      bad({ scale: "relative", profile: 0.1, deviate: { kind: "uniform", low: -1.7e308, high: 1.7e308 } }),
    ).toThrow(InvalidInputError);
    // A table the spin description does not have.
    expect(() =>
      nominalImpact(analysis([{ members: [{ coefficient: "pitchDamping", uncertainty: { scale: "absolute", profile: 1 } }] }])),
    ).toThrow(InvalidInputError);
    // An unknown coefficient name or setting.
    expect(() =>
      nominalImpact({
        ...analysis([]),
        coefficientUncertainties: [
          { members: [{ coefficient: "drag" as "liftForce", uncertainty: { scale: "relative", profile: 0.1 } }] },
        ],
      }),
    ).toThrow(InvalidInputError);
    expect(() => nominalImpact({ ...analysis([]), failedSamples: "skip" as "count" })).toThrow(InvalidInputError);
  });

  it("builds the SPIN-73 uncertainties from the report's probable errors", () => {
    // Table 1 of the report: 3.0 at Mach 0.8, 1.05, 1.5 and 2.0 (pitch
    // damping); halved for this library's normalisation and divided by the
    // upper quartile of the normal distribution, 0.674 489 750 196 081 7.
    const quartile = 0.6744897501960817;
    expect(relative(standardDeviationFromProbableError(1), 1 / quartile)).toBeLessThan(1e-15);
    expect(() => standardDeviationFromProbableError(-1)).toThrow(InvalidInputError);
    const pitch = spin73PitchDampingUncertainty("full");
    expect(pitch.scale).toBe("absolute");
    expect(pitch.acrossMach).toBe("full");
    expect(pitch.deviate).toEqual({ kind: "normal" });
    const knots = pitch.profile as readonly (readonly [number, number])[];
    expect(knots.map(([mach]) => mach)).toEqual([0.8, 1.05, 1.5, 2.0]);
    for (const [, value] of knots) expect(relative(value, 1.5 / quartile)).toBeLessThan(1e-15);
    const magnus = spin73MagnusMomentUncertainty("independent");
    expect(magnus.acrossMach).toBe("independent");
    const magnusKnots = magnus.profile as readonly (readonly [number, number])[];
    expect(magnusKnots.map(([mach]) => mach)).toEqual([0.8, 0.95, 1.1, 1.2, 1.5, 2.0, 2.5]);
    expect(relative(magnusKnots[0]![1], 0.09 / quartile)).toBeLessThan(1e-15);
    expect(relative(magnusKnots[6]![1], 0.06 / quartile)).toBeLessThan(1e-15);
    expect(() => spin73MagnusMomentUncertainty("partly" as "full")).toThrow(InvalidInputError);
    // It is refused for a table with nodes outside Mach 0.8 to 2.5, and
    // accepted with knots of the caller's own added.
    const withMagnus = (uncertainty: typeof magnus): UncertaintyAnalysis => {
      const base = analysis([{ members: [{ coefficient: "magnusMoment", uncertainty }] }]);
      const spin = base.shot.projectile.spin!;
      return { ...base, shot: { ...base.shot, projectile: { ...base.shot.projectile, spin: { ...spin, magnusMoment: constant(0.1) } } } };
    };
    expect(() => nominalImpact(withMagnus(magnus))).toThrow(InvalidInputError);
    const extended = { ...magnus, profile: [[0, 0.2], ...magnusKnots, [5, 0.2]] as const };
    expect(nominalImpact(withMagnus(extended)).windage).toBeGreaterThan(0);
  });
});
