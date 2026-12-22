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
  type Moore72TableOptions,
  NotAvailableError,
  OutOfRangeError,
  type Projectile,
  type Shot,
  type SpinProperties,
  dragCoefficient,
  estimateMoore72,
  init,
  moore72CoefficientTable,
  moore72CoefficientsAt,
  ownDragCoefficient,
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

  // Spin properties of the sample body (reference diameter 0.127 m)
  // without coefficient tables; the mass, inertias and twist are inputs
  // of these tests.
  const SPIN: SpinProperties = {
    mass: 31.75,
    diameter: 0.127,
    axialMomentOfInertia: 0.076,
    transverseMomentOfInertia: 0.75,
    twist: { length: 3.175, direction: "right" },
  };

  it("builds tables that hold the estimate and convert it exactly", () => {
    const estimate = estimateMoore72(SAMPLE);
    const moment = moore72CoefficientTable(SAMPLE, "overturningMoment");
    expect(moment.interpolation).toBe("monotoneCubic");
    expect(moment.points).toEqual(estimate.nodes.map((n) => [n.mach, n.overturningMomentSlope]));
    // Transfer: C_Mα about the centre of gravity = C_Nα (x_cg − x_cp).
    for (const n of estimate.nodes) {
      expect(n.overturningMomentSlope).toBeCloseTo(n.normalForceSlope * (2.9 - n.centerOfPressure), 12);
    }
    // Lift: C_Lα = C_Nα − C_D0 with the projectile's own drag. A constant
    // drag coefficient of 0.3 that is the projectile's own (form factor
    // 1): the table is C_Nα − 0.3.
    const own = moore72CoefficientTable(SAMPLE, "liftForce", {
      projectile: {
        drag: { kind: "constant", dragCoefficient: 0.3 },
        mass: 31.75,
        diameter: 0.127,
        formFactor: 1,
        spin: SPIN,
      },
      interpolation: "linear",
    });
    expect(own.interpolation).toBe("linear");
    expect(own.points).toHaveLength(estimate.nodes.length);
    own.points.forEach(([mach, value], i) => {
      const n = estimate.nodes[i]!;
      expect(mach).toBe(n.mach);
      expect(Math.abs(value + 0.3 - n.normalForceSlope)).toBeLessThan(1e-14);
    });
    // The same drag model with a ballistic coefficient that makes the
    // form factor 2: m/d² = 31.75/0.127² = 1968.504 kg/m², so C =
    // 984.252 kg/m² (by hand, 31.75/(2 × 0.016129)). The projectile's
    // drag coefficient is then 0.6, and the table is C_Nα − 0.6.
    const scaled = moore72CoefficientTable(SAMPLE, "liftForce", {
      projectile: {
        drag: { kind: "constant", dragCoefficient: 0.3 },
        ballisticCoefficient: { value: 31.75 / (2 * 0.016129) },
        spin: SPIN,
      },
    });
    scaled.points.forEach(([, value], i) => {
      expect(Math.abs(value + 0.6 - estimate.nodes[i]!.normalForceSlope)).toBeLessThan(1e-13);
    });
    // The lift force needs the projectile, with its spin properties, of
    // the diameter of the geometry.
    expect(thrown(() => moore72CoefficientTable(SAMPLE, "liftForce"))).toBeInstanceOf(InvalidInputError);
    expect(
      thrown(() =>
        moore72CoefficientTable(SAMPLE, "liftForce", {
          projectile: { drag: { kind: "g7" }, ballisticCoefficient: { value: 1000 } },
        }),
      ),
    ).toBeInstanceOf(InvalidInputError);
    expect(
      thrown(() =>
        moore72CoefficientTable(SAMPLE, "liftForce", {
          projectile: {
            drag: { kind: "g7" },
            ballisticCoefficient: { value: 1000 },
            spin: { ...SPIN, diameter: 0.13 },
          },
        }),
      ),
    ).toBeInstanceOf(InvalidInputError);
    // A drag model alone is not an option.
    expect(
      thrown(() =>
        moore72CoefficientTable(SAMPLE, "liftForce", { drag: { kind: "g7" } } as unknown as Moore72TableOptions),
      ),
    ).toBeInstanceOf(InvalidInputError);
  });

  it("gives the projectile's own drag coefficient", () => {
    // m/d² = 31.75/0.127² = 31.75/0.016129 = 1968.504 kg/m². With a
    // ballistic coefficient of half that, the form factor is 2: the
    // projectile's drag coefficient is twice the drag model's.
    const half = 31.75 / (2 * 0.016129);
    const constant: Projectile = {
      drag: { kind: "constant", dragCoefficient: 0.3 },
      ballisticCoefficient: { value: half },
      spin: SPIN,
    };
    expect(Math.abs(ownDragCoefficient(constant, 0.9, 306) - 0.6)).toBeLessThan(1e-15);
    const g7: Projectile = { drag: { kind: "g7" }, ballisticCoefficient: { value: half }, spin: SPIN };
    expect(Math.abs(ownDragCoefficient(g7, 0.9, 306) - 2 * dragCoefficient({ kind: "g7" }, 0.9))).toBeLessThan(1e-15);
    // By mass, diameter and form factor: the form factor is the ratio.
    const formed: Projectile = { drag: { kind: "g7" }, mass: 31.75, diameter: 0.127, formFactor: 1.25, spin: SPIN };
    expect(
      Math.abs(ownDragCoefficient(formed, 0.9, 306) - 1.25 * dragCoefficient({ kind: "g7" }, 0.9)),
    ).toBeLessThan(1e-15);
    // Velocity bands: the airspeed selects the band, and a bound belongs
    // to the band above it. Form factor 2 below 300 m/s, 1 from 300 m/s.
    const banded: Projectile = {
      drag: { kind: "constant", dragCoefficient: 0.3 },
      ballisticCoefficient: {
        bands: [
          [0, half],
          [300, 2 * half],
        ],
      },
      spin: SPIN,
    };
    expect(Math.abs(ownDragCoefficient(banded, 0.9, 299.9) - 0.6)).toBeLessThan(1e-15);
    expect(Math.abs(ownDragCoefficient(banded, 0.9, 300) - 0.3)).toBeLessThan(1e-15);
    // It is the drag the lift force table takes off the normal force.
    const table = moore72CoefficientTable(SAMPLE, "liftForce", { projectile: g7, interpolation: "linear" });
    const [mach, lift] = table.points.find(([m]) => m === 0.9)!;
    expect(
      Math.abs(lift - (moore72CoefficientsAt(SAMPLE, mach).normalForceSlope - ownDragCoefficient(g7, mach, 306))),
    ).toBeLessThan(1e-14);
    // Errors: no spin properties, an airspeed that is not a speed, a Mach
    // number outside the drag model.
    const noSpin = thrown(() => ownDragCoefficient({ drag: { kind: "g7" }, ballisticCoefficient: { value: half } }, 0.9, 306));
    expect(noSpin).toBeInstanceOf(InvalidInputError);
    expect((noSpin as InvalidInputError).details).toMatchObject({ kind: "MissingProjectileData" });
    expect(thrown(() => ownDragCoefficient(g7, 0.9, -1))).toBeInstanceOf(InvalidInputError);
    expect(thrown(() => ownDragCoefficient(g7, 5.5, 1870))).toBeInstanceOf(OutOfRangeError);
  });

  it("places velocity bands with the speed of sound", () => {
    const estimate = estimateMoore72(SAMPLE);
    // Form factor 2 below 300 m/s and 1 from 300 m/s, with a constant
    // reference drag coefficient of 0.3: the projectile's drag is 0.6
    // below Mach 300/340 and 0.3 from there.
    const projectile = {
      drag: { kind: "constant", dragCoefficient: 0.3 },
      ballisticCoefficient: {
        bands: [
          [0, 31.75 / (2 * 0.016129)],
          [300, 31.75 / 0.016129],
        ],
      },
      spin: SPIN,
    } as const;
    const table = moore72CoefficientTable(SAMPLE, "liftForce", {
      projectile,
      speedOfSound: 340,
      interpolation: "linear",
    });
    // The grid and the two sides of the bound.
    expect(table.points).toHaveLength(estimate.nodes.length + 2);
    const bound = 300 / 340;
    for (const [mach, value] of table.points) {
      const node = moore72CoefficientsAt(SAMPLE, mach);
      const drag = mach * 340 < 300 ? 0.6 : 0.3;
      expect(Math.abs(value + drag - node.normalForceSlope)).toBeLessThan(1e-13);
    }
    const sides = table.points.filter(([mach]) => Math.abs(mach - bound) < 1e-12);
    expect(sides).toHaveLength(2);
    expect(Math.abs(sides[1]![1] - sides[0]![1] - 0.3)).toBeLessThan(1e-12);
    // The drag steps at the bound, so the monotone cubic rule (the
    // default) is refused: only the linear rule keeps the two sides apart.
    const cubic = thrown(() => moore72CoefficientTable(SAMPLE, "liftForce", { projectile, speedOfSound: 340 }));
    expect(cubic).toBeInstanceOf(InvalidInputError);
    expect((cubic as InvalidInputError).details).toMatchObject({ kind: "Moore72LiftForceStep" });
    const step = (cubic as InvalidInputError).details;
    if (step.kind === "Moore72LiftForceStep") {
      // The upper side of the bound.
      expect(Math.abs(step.mach - 300 / 340)).toBeLessThan(2.5e-16);
    }
    expect((cubic as Error).message).toContain('pass `interpolation: "linear"`');
    expect((cubic as Error).message).not.toContain("NaN");
    // The same holds for a drag model that steps at its zone limits.
    const ingalls = { drag: { kind: "ingalls" }, ballisticCoefficient: { value: 2000 }, spin: SPIN } as const;
    expect(thrown(() => moore72CoefficientTable(SAMPLE, "liftForce", { projectile: ingalls }))).toBeInstanceOf(
      InvalidInputError,
    );
    // Three zone limits lie in the table (790, 970 and 1230 ft/s), each
    // with both sides.
    expect(
      moore72CoefficientTable(SAMPLE, "liftForce", { projectile: ingalls, interpolation: "linear" }).points,
    ).toHaveLength(estimate.nodes.length + 6);
    // Without a speed of sound the bands cannot be placed.
    const error = thrown(() => moore72CoefficientTable(SAMPLE, "liftForce", { projectile, interpolation: "linear" }));
    expect(error).toBeInstanceOf(InvalidInputError);
    expect((error as InvalidInputError).details).toMatchObject({ kind: "Moore72SpeedOfSoundMissing" });
    expect((error as Error).message).toContain("speedOfSound");
  });

  it("covers the Mach numbers the drag model covers", () => {
    // The G1 function starts above Mach 0: so does the lift table.
    const g1 = moore72CoefficientTable(SAMPLE, "liftForce", {
      projectile: { drag: { kind: "g1" }, ballisticCoefficient: { value: 2000 }, spin: SPIN },
    });
    const first = g1.points[0]![0];
    expect(first).toBeGreaterThan(0.02);
    expect(first).toBeLessThan(0.04);
    expect(g1.points[g1.points.length - 1]![0]).toBe(1.18);
    expect(dragCoefficient({ kind: "g1" }, first)).toBeGreaterThan(0);
    expect(thrown(() => dragCoefficient({ kind: "g1" }, first - 1e-9))).toBeInstanceOf(OutOfRangeError);
    // A drag table from Mach 0.5 to 1.0.
    const partial = moore72CoefficientTable(SAMPLE, "liftForce", {
      projectile: {
        drag: { kind: "table", points: [[0.5, 0.14], [1, 0.4]] },
        mass: 31.75,
        diameter: 0.127,
        formFactor: 1,
        spin: SPIN,
      },
    });
    expect(partial.points[0]![0]).toBe(0.5);
    expect(partial.points[partial.points.length - 1]![0]).toBe(1);
    // A drag table that starts above Mach 1.18 has nothing in common.
    const none = thrown(() =>
      moore72CoefficientTable(SAMPLE, "liftForce", {
        projectile: {
          drag: { kind: "table", points: [[1.5, 0.35], [3, 0.3]] },
          mass: 31.75,
          diameter: 0.127,
          formFactor: 1,
          spin: SPIN,
        },
      }),
    );
    expect(none).toBeInstanceOf(OutOfRangeError);
  });

  it("supplies the two tables a modified point-mass trajectory needs below Mach 1.18", () => {
    // One calibre of the frustum body is 0.1 m; the mass, inertias, twist
    // and ballistic coefficient are inputs of this test.
    const projectile: Projectile = {
      drag: { kind: "g7" },
      ballisticCoefficient: { value: 1500 },
      spin: {
        mass: 10,
        diameter: 0.1,
        axialMomentOfInertia: 0.012,
        transverseMomentOfInertia: 0.11,
        twist: { length: 2, direction: "right" },
        // An input of this test, not an estimate.
        spinDamping: { points: [[0, -0.012], [1.2, -0.012]] },
      },
    };
    const shot: Shot = {
      projectile: {
        ...projectile,
        spin: {
          ...projectile.spin!,
          overturningMoment: moore72CoefficientTable(FRUSTUM, "overturningMoment"),
          liftForce: moore72CoefficientTable(FRUSTUM, "liftForce", { projectile }),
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
