// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The Moore 1972 normal-force estimator through the package. Expected
// values are printed in F. G. Moore, Body Alone Aerodynamics of Guided and
// Unguided Projectiles at Subsonic, Transonic and Supersonic Mach Numbers,
// NWL Technical Report TR-2796 (1972), Appendix B: the sample case (input
// p. B-52, output p. B-53), or are hand arithmetic from the listing's
// statements and tabulated values, as noted.

import { beforeAll, describe, expect, it } from "vitest";
import {
  InvalidInputError,
  MOORE72_MACH_RANGE,
  MOORE72_SAMPLE_MACH_SPAN,
  type Moore72Geometry,
  NotAvailableError,
  OutOfRangeError,
  type Shot,
  estimateMoore72,
  init,
  moore72CoefficientTable,
  moore72CoefficientsAt,
  trajectory,
} from "../src/index.js";

beforeAll(() => init());

// The sample input: ten body points in calibres, eight along the nose.
const SAMPLE: Moore72Geometry = {
  kind: "points",
  referenceDiameter: 0.127,
  points: [
    [0.0, 0.0828], [0.395, 0.1711], [0.79, 0.2498], [1.1849, 0.3188], [1.58, 0.3784],
    [1.9749, 0.4287], [2.37, 0.4698], [2.7499, 0.5], [4.1997, 0.5], [5.2, 0.3683],
  ],
  nosePointCount: 8,
  centerOfGravityCalibers: 2.9,
};

// A cone frustum nose from radius 0.1 to 0.5 over 2.5 calibres, a
// 2-calibre cylinder and a 0.5-calibre boattail to a base diameter of 0.9;
// one calibre is 0.1 m.
const FRUSTUM: Moore72Geometry = {
  kind: "profile",
  profile: {
    start: { x: 0, radius: 0.01 },
    segments: [
      { kind: "line", x: 0.25, radius: 0.05 },
      { kind: "line", x: 0.45, radius: 0.05 },
      { kind: "line", x: 0.5, radius: 0.045 },
    ],
  },
  centerOfGravity: 0.29,
};

function thrown(f: () => unknown): unknown {
  try {
    f();
  } catch (error) {
    return error;
  }
  throw new Error("expected an error");
}

describe("Moore 1972 estimate", () => {
  it("reproduces the cells of the report's sample output that depend on nothing doubtful", () => {
    // p. B-53, columns CN (= CNAL times the angle of attack, 0.5 degree
    // as 0.5/57.2958 rad) and CNAL, to half a unit of the last digit.
    const alpha = 0.5 / 57.2958;
    const cells: readonly (readonly [number, number, number | null])[] = [
      [1.05, 0.0126, 1.448], [1.0, 0.012, 1.372], [0.95, 0.0116, null],
      [0.9, 0.0118, null], [0.7, 0.0119, 1.366], [0.5, 0.012, 1.376],
    ];
    for (const [mach, cn, cnal] of cells) {
      const node = moore72CoefficientsAt(SAMPLE, mach);
      expect(Math.abs(node.normalForceSlope * alpha - cn)).toBeLessThanOrEqual(0.00005 + 1e-9);
      if (cnal !== null) expect(Math.abs(node.normalForceSlope - cnal)).toBeLessThanOrEqual(0.0005 + 1e-9);
      expect(node.withinSampleMachSpan).toBe(true);
    }
  });

  it("agrees with hand arithmetic where every lookup is a tabulated value", () => {
    // Mach 0.8: nose 2.15 − 2.6 × 0.16 = 1.734; afterbody 0.207 (2
    // calibres); boattail slope −0.1 + 1/57.293 = −0.0825459, effective
    // base radius 0.4587271, term −2.6 × (1 − 4 × 0.4587271²) =
    // −0.4115225; sum 1.5294775. Moment about the nose −1.2717774 (arms
    // 1.4666658, 3.08, 4.6388250); about the centre of gravity at 2.9:
    // −1.2717774 + 1.5294775 × 2.9 = 3.1637074.
    const node = moore72CoefficientsAt(FRUSTUM, 0.8);
    expect(node.noseNormalForceSlope).toBeCloseTo(1.734, 12);
    expect(node.afterbodyNormalForceSlope).toBeCloseTo(0.207, 12);
    expect(Math.abs(node.boattailNormalForceSlope - -0.4115225)).toBeLessThan(5e-8);
    expect(Math.abs(node.normalForceSlope - 1.5294775)).toBeLessThan(5e-8);
    expect(Math.abs(node.pitchingMomentSlopeAboutNose - -1.2717774)).toBeLessThan(1e-7);
    expect(Math.abs(node.overturningMomentSlope - 3.1637074)).toBeLessThan(3e-7);
    expect(Math.abs(node.centerOfPressure - 0.831511)).toBeLessThan(1e-7);
  });

  it("describes the body it read and always warns above the sample span", () => {
    const estimate = estimateMoore72(FRUSTUM);
    expect(estimate.machRange).toEqual([0, 1.18]);
    expect(estimate.sampleMachSpan).toEqual([0.5, 1.05]);
    expect(MOORE72_MACH_RANGE).toEqual([0, 1.18]);
    expect(MOORE72_SAMPLE_MACH_SPAN).toEqual([0.5, 1.05]);
    expect(estimate.geometry.noseEndSlope).toBeCloseTo(0.16, 14);
    // Frustum volume π × 2.5 × (0.01 + 0.05 + 0.25)/3.
    expect(estimate.geometry.noseVolume).toBeCloseTo((Math.PI * 2.5 * 0.31) / 3, 12);
    expect(estimate.geometry.afterbodyLength).toBeCloseTo(2, 13);
    expect(estimate.geometry.meplatDiameter).toBeCloseTo(0.2, 14);
    expect(estimate.geometry.effectiveBoattailSlope).toBeCloseTo(-0.1 + 1 / 57.293, 14);
    expect(estimate.warnings).toEqual([{ kind: "aboveSampleMachSpan", above: 1.05, to: 1.18 }]);
    const machs = estimate.nodes.map((n) => n.mach);
    expect(machs[0]).toBe(0);
    expect(machs[machs.length - 1]).toBe(1.18);
    expect(machs.every((m, i) => i === 0 || m > machs[i - 1]!)).toBe(true);
    for (const mach of [0.5, 0.7, 0.9, 0.95, 1.0, 1.05]) expect(machs).toContain(mach);
    for (const n of estimate.nodes) {
      expect(n.withinSampleMachSpan).toBe(n.mach >= 0.5 && n.mach <= 1.05);
      // No afterbody term up to Mach 0.4, by the method's definition.
      expect(n.afterbodyNormalForceSlope === 0).toBe(n.mach <= 0.4);
    }
    // The sample body's boattail (7.5 degrees) is beyond the limit.
    const sample = estimateMoore72(SAMPLE);
    expect(sample.warnings[0]).toMatchObject({ kind: "boattailAngleLimited", usedSlope: -0.0872 });
    expect(sample.geometry.effectiveBoattailSlope).toBe(-0.0872);
    // A stated meplat wider than half a calibre is flagged.
    const blunt = estimateMoore72({
      kind: "dimensions", referenceDiameter: 0.1, noseLength: 2.5, noseEndSlope: 0.16, noseVolume: 0.81,
      afterbodyLength: 2, boattailLength: 0.5, baseDiameter: 0.9, centerOfGravityCalibers: 2.9,
      meplatDiameter: 0.6,
    });
    expect(blunt.warnings[0]).toEqual({ kind: "meplatLargerThanFitted", meplatDiameter: 0.6 });
    const plain = estimateMoore72({
      kind: "dimensions", referenceDiameter: 0.1, noseLength: 2.5, noseEndSlope: 0.16, noseVolume: 0.81,
      afterbodyLength: 2, boattailLength: 0.5, baseDiameter: 0.9, centerOfGravityCalibers: 2.9,
    });
    expect(plain.geometry.meplatDiameter).toBeNull();
  });

  it("refuses bodies outside the offered class, by name", () => {
    const pointed: Moore72Geometry = {
      kind: "profile",
      profile: {
        start: { x: 0, radius: 0 },
        segments: [
          { kind: "line", x: 0.25, radius: 0.05 },
          { kind: "line", x: 0.45, radius: 0.05 },
          { kind: "line", x: 0.5, radius: 0.045 },
        ],
      },
      centerOfGravity: 0.29,
    };
    const error = thrown(() => estimateMoore72(pointed));
    expect(error).toBeInstanceOf(NotAvailableError);
    expect(error).not.toBeInstanceOf(InvalidInputError);
    const details = (error as NotAvailableError).details;
    expect(details.kind).toBe("Moore72GeometryWithheld");
    if (details.kind === "Moore72GeometryWithheld") {
      expect(details.feature).toBe("a sharp-pointed nose");
      expect(details.reason.length).toBeGreaterThan(0);
    }
    const banded = thrown(() =>
      estimateMoore72({
        kind: "geometry",
        geometry: {
          referenceDiameter: 0.1, totalLength: 5, noseLength: 2.5, headshape: 0.5,
          boundaryLayer: "turbulentTurbulent", boattailLength: 0.5, baseDiameter: 0.9, meplatDiameter: 0.2,
          bandDiameter: 1.02,
        },
        centerOfGravityCalibers: 2.9,
      }),
    );
    expect(banded).toBeInstanceOf(NotAvailableError);
    expect((banded as NotAvailableError).details).toMatchObject({
      feature: "a step in the profile (a rotating band, a cannelure or a shoulder)",
    });
    // Invalid values and shapes are invalid input.
    expect(thrown(() => estimateMoore72({ ...SAMPLE, nosePointCount: 4 }))).toBeInstanceOf(InvalidInputError);
    expect(thrown(() => estimateMoore72({ ...SAMPLE, nosePointCount: 7.5 }))).toBeInstanceOf(InvalidInputError);
    expect(thrown(() => estimateMoore72({ ...SAMPLE, centerOfGravityCalibers: 6 }))).toBeInstanceOf(
      InvalidInputError,
    );
    expect(thrown(() => estimateMoore72({ kind: "sketch" } as unknown as Moore72Geometry))).toBeInstanceOf(
      InvalidInputError,
    );
    // Nothing is extrapolated in Mach number.
    const high = thrown(() => moore72CoefficientsAt(SAMPLE, 1.19));
    expect(high).toBeInstanceOf(OutOfRangeError);
    expect((high as OutOfRangeError).details).toMatchObject({ kind: "MachOutOfRange", min: 0, max: 1.18 });
  });

  it("builds tables that hold the estimate and convert it exactly", () => {
    const estimate = estimateMoore72(SAMPLE);
    const moment = moore72CoefficientTable(SAMPLE, "overturningMoment");
    expect(moment.interpolation).toBe("monotoneCubic");
    expect(moment.points).toEqual(estimate.nodes.map((n) => [n.mach, n.overturningMomentSlope]));
    // Transfer: C_Mα about the centre of gravity = C_Nα (x_cg − x_cp).
    for (const n of estimate.nodes) {
      expect(n.overturningMomentSlope).toBeCloseTo(n.normalForceSlope * (2.9 - n.centerOfPressure), 12);
    }
    // Lift: C_Lα = C_Nα − C_D0, here with a constant drag coefficient.
    const lift = moore72CoefficientTable(SAMPLE, "liftForce", {
      drag: { kind: "constant", dragCoefficient: 0.3 },
      interpolation: "linear",
    });
    expect(lift.interpolation).toBe("linear");
    expect(lift.points).toEqual(estimate.nodes.map((n) => [n.mach, n.normalForceSlope - 0.3]));
    // The lift force needs the drag model.
    expect(thrown(() => moore72CoefficientTable(SAMPLE, "liftForce"))).toBeInstanceOf(InvalidInputError);
    // A drag model that does not cover Mach 0 to 1.18 is not extrapolated.
    const partial = thrown(() =>
      moore72CoefficientTable(SAMPLE, "liftForce", {
        drag: { kind: "table", points: [[0.5, 0.14], [1, 0.4], [3, 0.3]] },
      }),
    );
    expect(partial).toBeInstanceOf(OutOfRangeError);
  });

  it("supplies the two tables a modified point-mass trajectory needs below Mach 1.18", () => {
    const drag = { kind: "g7" } as const;
    const shot: Shot = {
      projectile: {
        drag,
        ballisticCoefficient: { value: 150 },
        spin: {
          mass: 0.0113,
          diameter: 0.00782,
          axialMomentOfInertia: 7.2e-8,
          transverseMomentOfInertia: 7.4e-7,
          twist: { length: 0.2, direction: "right" },
          // An input of this test, not an estimate.
          spinDamping: { points: [[0, -0.012], [1.2, -0.012]] },
          overturningMoment: moore72CoefficientTable(FRUSTUM, "overturningMoment"),
          liftForce: moore72CoefficientTable(FRUSTUM, "liftForce", { drag }),
        },
      },
      atmosphere: { kind: "standard" },
      muzzleVelocity: 300,
      model: { kind: "modifiedPointMass", yawOfRepose: "classical" },
    };
    const table = trajectory(shot, [100, 200]);
    expect(table).toHaveLength(2);
    // A right-hand twist drifts to the right, and more with distance.
    expect(table[0]!.windage).toBeGreaterThan(0);
    expect(table[1]!.windage).toBeGreaterThan(table[0]!.windage);
  });
});
