// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Miller's empirical stability rule through this package, against numbers
// printed in its sources:
//
// - D. Miller, "A New Rule for Estimating Rifling Twist", Precision
//   Shooting, March 2005, pp. 43-48, section III, Case 1: m = 168 gr,
//   d = 0.308 in, l = 3.98 calibres, s = 1.80 at 2800 ft/s gives a twist
//   of 11.65 in (two decimals, so 0.005 in is allowed);
// - D. Miller, "How Good Are Simple Rules For Estimating Rifling Twist",
//   Precision Shooting, June 2009, Table I (p. 49) and Table II (p. 50),
//   two cases: 4.32 mm Ball, m = 27.5 gr, d = 0.172 in, l = 3.89,
//   s = 1.48, v = 3696 ft/s, "Tv Miller" 7.53 in; Federal 68 gr,
//   m = 68.0 gr, d = 0.224 in, l = 4.17, s = 1.73, v = 1120 ft/s,
//   "Tv Miller" 7.11 in (two decimals, so 0.005 in is allowed);
// - M. W. Courtney and D. G. Miller, "A Stability Formula for
//   Plastic-Tipped Bullets, Part 2", arXiv:1410.5737, p. 2 and Table 1:
//   a 53 gr bullet with L = 0.829 in and L_m = 0.688 in at 1303 ft/s,
//   Eqn 1 0.734 and Eqn 2 1.034 (three decimals, so their ratio is good
//   to 1.3e-3 relative; 2e-3 is allowed). The paper does not print the
//   bullet's diameter; 0.224 in is taken.
//
// The other expected values are closed forms evaluated here.

import { beforeAll, describe, expect, it } from "vitest";
import {
  type MillerStability,
  InvalidInputError,
  MILLER_REFERENCE_AIR_DENSITY,
  MILLER_REFERENCE_MUZZLE_VELOCITY,
  init,
  millerStabilityFactor,
  millerTwistFor,
  units,
} from "../src/index.js";

beforeAll(() => init());

/** A rule for a mass (gr), a diameter (in), a length (calibres) and a twist (in). */
function rule(grains: number, diameter: number, calibers: number, twist = 12): MillerStability {
  return {
    mass: units.fromGrains(grains),
    diameter: units.fromInches(diameter),
    length: units.fromInches(calibers * diameter),
    twist: { length: units.fromInches(twist), direction: "right" },
  };
}

describe("Miller's stability rule", () => {
  it("reproduces Case 1 of the 2005 article", () => {
    const estimate = millerTwistFor(rule(168, 0.308, 3.98), 1.8);
    expect(Math.abs(units.toInches(estimate.twist.length) - 11.65)).toBeLessThanOrEqual(0.005);
    expect(estimate.twist.direction).toBe("right");
    expect(estimate.lengthOutsideTestedRange).toBe(false);
    expect(estimate.velocityOutsideTestedRange).toBe(false);
    expect(estimate.plasticTipForm).toBe(false);
  });

  it("reproduces two twists of Table II of the 2009 article", () => {
    const fast = { ...rule(27.5, 0.172, 3.89), muzzleVelocity: units.fromFeetPerSecond(3696) };
    expect(Math.abs(units.toInches(millerTwistFor(fast, 1.48).twist.length) - 7.53)).toBeLessThanOrEqual(0.005);
    const slow = { ...rule(68.0, 0.224, 4.17), muzzleVelocity: units.fromFeetPerSecond(1120) };
    expect(Math.abs(units.toInches(millerTwistFor(slow, 1.73).twist.length) - 7.11)).toBeLessThanOrEqual(0.005);
  });

  it("is the inverse of the twist it estimates", () => {
    const bullet = { ...rule(168, 0.308, 3.98), muzzleVelocity: 790, airDensity: 1.1 };
    const twist = millerTwistFor(bullet, 1.6).twist;
    const back = millerStabilityFactor({ ...bullet, twist }).value;
    expect(Math.abs(back - 1.6) / 1.6).toBeLessThanOrEqual(1e-13);
  });

  it("changes only the inertia term for a plastic tip", () => {
    const d = 0.224;
    const original = { ...rule(53, d, 0.829 / d), muzzleVelocity: units.fromFeetPerSecond(1303) };
    const tipped = { ...original, metalLength: units.fromInches(0.688) };
    const ratio = millerStabilityFactor(tipped).value / millerStabilityFactor(original).value;
    const closedForm = (1 + (0.829 / d) ** 2) / (1 + (0.688 / d) ** 2);
    expect(Math.abs(ratio - closedForm) / closedForm).toBeLessThanOrEqual(1e-13);
    const printed = 1.034 / 0.734;
    expect(Math.abs(ratio - printed) / printed).toBeLessThanOrEqual(2e-3);
    expect(millerStabilityFactor(tipped).plasticTipForm).toBe(true);
    expect(millerStabilityFactor(original).plasticTipForm).toBe(false);
    // A metal length equal to the length is the original rule.
    expect(millerStabilityFactor({ ...original, metalLength: original.length }).value).toBe(
      millerStabilityFactor(original).value,
    );
  });

  it("defaults to the reference velocity and air density", () => {
    // 2800 ft/s and 0.075126 lb/ft³ (Miller 2005).
    expect(MILLER_REFERENCE_MUZZLE_VELOCITY).toBe(units.fromFeetPerSecond(2800));
    expect(Math.abs(units.toPoundsPerCubicFoot(MILLER_REFERENCE_AIR_DENSITY) - 0.075126)).toBeLessThanOrEqual(1e-15);
    const bullet = rule(168, 0.308, 3.98);
    const plain = millerStabilityFactor(bullet).value;
    const explicit = millerStabilityFactor({
      ...bullet,
      muzzleVelocity: MILLER_REFERENCE_MUZZLE_VELOCITY,
      airDensity: MILLER_REFERENCE_AIR_DENSITY,
    }).value;
    expect(Math.abs(explicit - plain) / plain).toBeLessThanOrEqual(1e-14);
    // Twice the air density halves the stability factor.
    const dense = millerStabilityFactor({ ...bullet, airDensity: 2 * MILLER_REFERENCE_AIR_DENSITY }).value;
    expect(Math.abs(dense - plain / 2) / plain).toBeLessThanOrEqual(1e-14);
  });

  it("holds the velocity correction below 1120 ft/s and flags it", () => {
    const bullet = rule(168, 0.308, 3.98);
    const atFloor = millerStabilityFactor({ ...bullet, muzzleVelocity: units.fromFeetPerSecond(1120) });
    const below = millerStabilityFactor({ ...bullet, muzzleVelocity: units.fromFeetPerSecond(900) });
    expect(below.value).toBe(atFloor.value);
    expect(atFloor.velocityOutsideTestedRange).toBe(false);
    expect(below.velocityOutsideTestedRange).toBe(true);
    const ratio = atFloor.value / millerStabilityFactor(bullet).value;
    expect(Math.abs(ratio - Math.cbrt(1120 / 2800))).toBeLessThanOrEqual(1e-13);
  });

  it("flags a length outside the tested cases and still answers", () => {
    const long = millerStabilityFactor(rule(180, 0.264, 6.0, 7));
    expect(long.lengthOutsideTestedRange).toBe(true);
    expect(long.value).toBeGreaterThan(0);
    expect(millerTwistFor(rule(180, 0.264, 6.0, 7), 1.5).lengthOutsideTestedRange).toBe(true);
  });

  it("does not flag the ends of the tested ranges", () => {
    // The shortest and longest bullets of Miller 2009, Table I: 3.14
    // calibres of 0.172 in and 5.48 calibres of 0.224 in; and its lowest
    // and highest velocities, 1120 and 3696 ft/s (exactly 341.376 and
    // 1126.5408 m/s).
    for (const [calibers, d] of [
      [3.14, 0.172],
      [5.48, 0.224],
      [3.14, 0.308],
      [5.48, 0.308],
    ] as const) {
      const bullet = rule(66, d, calibers, 6);
      expect(millerStabilityFactor(bullet).lengthOutsideTestedRange).toBe(false);
      expect(millerTwistFor(bullet, 1.5).lengthOutsideTestedRange).toBe(false);
    }
    expect(millerStabilityFactor(rule(66, 0.224, 5.48 * (1 + 1e-9), 6)).lengthOutsideTestedRange).toBe(true);
    expect(millerStabilityFactor(rule(26, 0.172, 3.14 * (1 - 1e-9), 6)).lengthOutsideTestedRange).toBe(true);
    const bullet = rule(168, 0.308, 3.98);
    for (const muzzleVelocity of [units.fromFeetPerSecond(1120), units.fromFeetPerSecond(3696), 341.376, 1126.5408]) {
      expect(millerStabilityFactor({ ...bullet, muzzleVelocity }).velocityOutsideTestedRange).toBe(false);
      expect(millerTwistFor({ ...bullet, muzzleVelocity }, 1.5).velocityOutsideTestedRange).toBe(false);
    }
    expect(
      millerStabilityFactor({ ...bullet, muzzleVelocity: units.fromFeetPerSecond(3696) * (1 + 1e-9) })
        .velocityOutsideTestedRange,
    ).toBe(true);
    // The total length is the one compared, not the metal length.
    const tipped = { ...rule(53, 0.224, 3.5), metalLength: units.fromInches(3.0 * 0.224) };
    expect(millerStabilityFactor(tipped).lengthOutsideTestedRange).toBe(false);
  });

  it("keeps the direction of the twist", () => {
    const left = { ...rule(168, 0.308, 3.98), twist: { length: 0.3, direction: "left" as const } };
    expect(millerTwistFor(left, 1.5).twist.direction).toBe("left");
  });

  it("refuses invalid input", () => {
    const bullet = rule(168, 0.308, 3.98);
    const attempts: (() => unknown)[] = [
      () => millerStabilityFactor({ ...bullet, mass: 0 }),
      () => millerStabilityFactor({ ...bullet, diameter: -1 }),
      () => millerStabilityFactor({ ...bullet, length: Number.NaN }),
      () => millerStabilityFactor({ ...bullet, metalLength: bullet.length * 1.01 }),
      () => millerStabilityFactor({ ...bullet, muzzleVelocity: 0 }),
      () => millerStabilityFactor({ ...bullet, airDensity: 0 }),
      () => millerTwistFor(bullet, 0),
      () => millerTwistFor(bullet, Number.POSITIVE_INFINITY),
    ];
    for (const attempt of attempts) {
      let error: unknown;
      try {
        attempt();
      } catch (thrown) {
        error = thrown;
      }
      expect(error).toBeInstanceOf(InvalidInputError);
      expect((error as InvalidInputError).kind).toBe("InvalidParameter");
    }
    // Unknown fields are rejected.
    expect(() => millerStabilityFactor({ ...bullet, tipLength: 0.004 } as MillerStability)).toThrow(InvalidInputError);
  });
});
