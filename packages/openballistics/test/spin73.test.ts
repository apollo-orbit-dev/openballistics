// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The SPIN-73 coefficient estimator through the package. Expected values
// are printed in R. H. Whyte, SPIN-73, An Updated Version of the SPINNER
// Computer Program, Picatinny Arsenal Technical Report 4588 (1973),
// Table 5 (printed p. 38), with three decimals: each estimate, in the
// report's normalisation, must lie within 0.0005 of the printed value.
// Only cells that are clearly legible in the available copy of the report
// are listed, so some rows of a column are absent.

import { beforeAll, describe, expect, it } from "vitest";
import {
  InvalidInputError,
  NotAvailableError,
  SPIN73_MACH_NUMBERS,
  SPIN73_MAGNUS_MOMENT_PROBABLE_ERRORS,
  SPIN73_PITCH_DAMPING_PROBABLE_ERRORS,
  type Shot,
  type Spin73Geometry,
  estimateSpin73,
  init,
  spin73CoefficientTable,
  trajectory,
} from "../src/index.js";

beforeAll(() => init());

// The case of Table 5: total length 9.000 and boattail 0.000 calibres as
// echoed; centre of gravity 5.050. The nose length does not enter the
// three columns tested.
const TABLE_5: Spin73Geometry = { referenceDiameter: 0.105, totalLength: 9, noseLength: 2, centerOfGravity: 5.05 };

// [row of the printout (1 to 17), printed value], Table 5, p. 38.
const CLP: readonly (readonly [number, number])[] = [
  [1, -0.059], [2, -0.059], [3, -0.057], [4, -0.048], [5, -0.041], [6, -0.039], [7, -0.039], [8, -0.039],
  [9, -0.038], [12, -0.037], [13, -0.036], [14, -0.034], [15, -0.033], [16, -0.032], [17, -0.031],
];
const CYPA: readonly (readonly [number, number])[] = [
  [1, -1.44], [2, -1.44], [3, -1.44], [4, -1.62], [5, -2.07], [6, -1.89], [7, -1.71], [8, -1.62], [9, -1.44],
  [10, -1.44], [11, -1.44], [12, -1.44], [13, -1.44], [14, -1.44], [15, -1.44], [16, -1.44], [17, -1.44],
];
const CMQ: readonly (readonly [number, number])[] = [
  [1, -71.175], [2, -71.175], [3, -71.175], [4, -74.409], [5, -76.706], [6, -80.734], [7, -80.487],
  [8, -85.099], [9, -90.441], [10, -100.139], [11, -114.066], [12, -120.066], [13, -126.066], [14, -132.066],
  [15, -132.066], [16, -126.066], [17, -117.066],
];

const PRINT_TOLERANCE = 0.0005 + 1e-9;

function thrown(f: () => unknown): unknown {
  try {
    f();
  } catch (error) {
    return error;
  }
  throw new Error("expected an error");
}

describe("SPIN-73 estimate", () => {
  it("reproduces the report's Table 5 in the report's normalisation", () => {
    const estimate = estimateSpin73(TABLE_5);
    expect(estimate.nodes.map((n) => n.mach)).toEqual(SPIN73_MACH_NUMBERS);
    for (const [row, printed] of CLP) {
      expect(Math.abs(estimate.reportRows[row - 1]!.clp - printed)).toBeLessThanOrEqual(PRINT_TOLERANCE);
    }
    for (const [row, printed] of CYPA) {
      expect(Math.abs(estimate.reportRows[row - 1]!.cypa - printed)).toBeLessThanOrEqual(PRINT_TOLERANCE);
    }
    for (const [row, printed] of CMQ) {
      expect(Math.abs(estimate.reportRows[row - 1]!.cmq! - printed)).toBeLessThanOrEqual(PRINT_TOLERANCE);
    }
  });

  it("gives half the report's coefficients in the library's convention", () => {
    const estimate = estimateSpin73(TABLE_5);
    // Table 5, row 1: CLP −.059, CYPA −1.440, CMQ −71.175, so −0.0295,
    // −0.72 and −35.5875 per pd/V and qd/V, within half the printed step.
    const node = estimate.nodes[0]!;
    expect(Math.abs(node.spinDamping - -0.0295)).toBeLessThanOrEqual(PRINT_TOLERANCE / 2);
    expect(Math.abs(node.magnusForce - -0.72)).toBeLessThanOrEqual(PRINT_TOLERANCE / 2);
    expect(Math.abs(node.pitchDamping! - -35.5875)).toBeLessThanOrEqual(PRINT_TOLERANCE / 2);
    estimate.nodes.forEach((n, i) => {
      const row = estimate.reportRows[i]!;
      expect(row.clp).toBe(2 * n.spinDamping);
      expect(row.cypa).toBe(2 * n.magnusForce);
      expect(row.cmq).toBe(2 * n.pitchDamping!);
    });
  });

  it("gives null, not a number, where a coefficient is not provided", () => {
    // Longer than 6 calibres: no Magnus moment or centre of pressure.
    const long = estimateSpin73(TABLE_5);
    expect(long.nodes.every((n) => n.magnusMoment === null && n.magnusCenterOfPressure === null)).toBe(true);
    expect(long.reportRows.every((r) => r.cnpa === null && r.cpf === null)).toBe(true);
    expect(long.availableMachRanges.magnusMoment).toEqual([]);
    expect(long.availableMachRanges.pitchDamping).toEqual([[0.01, 5]]);
    expect(long.warnings).toEqual([]);
    expect(long.withinComparisonRanges).toBe(true);

    // Boattailed: no pitch damping from Mach 1.1 to 2.5.
    const bullet: Spin73Geometry = {
      referenceDiameter: 0.00782,
      totalLength: 4.7,
      noseLength: 2.3,
      boattailLength: 0.5,
      centerOfGravity: 2.98,
    };
    const estimate = estimateSpin73(bullet);
    for (const n of estimate.nodes) {
      expect(n.pitchDamping === null).toBe(n.mach >= 1.1 && n.mach <= 2.5);
      expect(n.magnusMoment).not.toBeNull();
    }
    expect(estimate.availableMachRanges.pitchDamping).toEqual([
      [0.01, 1.05],
      [3, 5],
    ]);
    expect(estimate.warnings).toEqual(["caliberOutsideComparisons"]);
    expect(estimate.withinComparisonRanges).toBe(false);

    const error = thrown(() => spin73CoefficientTable(bullet, "pitchDamping"));
    expect(error).toBeInstanceOf(NotAvailableError);
    expect(error).not.toBeInstanceOf(InvalidInputError);
    const details = (error as NotAvailableError).details;
    expect(details.kind).toBe("Spin73CoefficientWithheld");
    if (details.kind === "Spin73CoefficientWithheld") {
      expect(details.coefficient).toBe("the pitch damping moment coefficient");
      expect([details.min, details.max]).toEqual([1.1, 2.5]);
      expect(details.reason.length).toBeGreaterThan(0);
    }
    const magnus = thrown(() => spin73CoefficientTable(TABLE_5, "magnusMoment"));
    expect(magnus).toBeInstanceOf(NotAvailableError);
    expect((magnus as NotAvailableError).details).toMatchObject({ min: 0.01, max: 5 });

    // The available part can still be tabulated.
    const high = spin73CoefficientTable(bullet, "pitchDamping", { machRange: [3, 5] });
    expect(high.points.map((p) => p[0])).toEqual([3, 4, 5]);
    expect(high.interpolation).toBe("monotoneCubic");
    expect(high.points.map((p) => p[1])).toEqual(estimate.nodes.slice(14).map((n) => n.pitchDamping));
  });

  it("builds tables that a shot accepts", () => {
    const table = spin73CoefficientTable(TABLE_5, "spinDamping", { interpolation: "linear" });
    expect(table.interpolation).toBe("linear");
    expect(table.points).toEqual(estimateSpin73(TABLE_5).nodes.map((n) => [n.mach, n.spinDamping]));
    const shot: Shot = {
      projectile: {
        drag: { kind: "g7" },
        mass: 0.0109,
        diameter: 0.00782,
        formFactor: 1,
        spin: {
          mass: 0.0109,
          diameter: 0.00782,
          axialMomentOfInertia: 7.2e-8,
          transverseMomentOfInertia: 5.4e-7,
          twist: { length: 0.3048, direction: "right" },
          spinDamping: table,
        },
      },
      atmosphere: { kind: "standard" },
      muzzleVelocity: 800,
    };
    const [point] = trajectory(shot, [300]);
    expect(Number.isFinite(point!.velocity)).toBe(true);
  });

  it("rejects invalid input", () => {
    for (const bad of [
      { ...TABLE_5, totalLength: 10.5 },
      { ...TABLE_5, totalLength: 2.4 },
      { ...TABLE_5, noseLength: 1.1 },
      { ...TABLE_5, boattailLength: 2.1 },
      { ...TABLE_5, centerOfGravity: 9 },
      { ...TABLE_5, referenceDiameter: 0 },
    ]) {
      expect((thrown(() => estimateSpin73(bad)) as InvalidInputError).kind).toBe("InvalidParameter");
    }
    expect(thrown(() => estimateSpin73({ ...TABLE_5, baseDiameter: 0.8 } as Spin73Geometry))).toBeInstanceOf(
      InvalidInputError,
    );
    expect(thrown(() => spin73CoefficientTable(TABLE_5, "liftForce" as "spinDamping"))).toBeInstanceOf(
      InvalidInputError,
    );
    // A Mach interval holding fewer than two of the 17 Mach numbers.
    expect(
      (thrown(() => spin73CoefficientTable(TABLE_5, "spinDamping", { machRange: [2.1, 2.9] })) as InvalidInputError)
        .kind,
    ).toBe("InvalidParameter");
  });

  it("checks a stated meplat and band against the report's limits", () => {
    // Report, Figure 1 (p. 27): meplat up to 0.35, band 1 to 1.06
    // calibres; p. 19: comparison cases to 0.26 and 1.05.
    expect(estimateSpin73({ ...TABLE_5, meplatDiameter: 0.26, bandDiameter: 1.05 }).warnings).toEqual([]);
    expect(estimateSpin73({ ...TABLE_5, meplatDiameter: 0.35, bandDiameter: 1.06 }).warnings).toEqual([
      "meplatOutsideComparisons",
      "bandOutsideComparisons",
    ]);
    for (const bad of [
      { ...TABLE_5, meplatDiameter: 0.36 },
      { ...TABLE_5, meplatDiameter: -0.01 },
      { ...TABLE_5, bandDiameter: 1.07 },
      { ...TABLE_5, bandDiameter: 0.99 },
    ]) {
      expect((thrown(() => estimateSpin73(bad)) as InvalidInputError).kind).toBe("InvalidParameter");
    }
    // They change no coefficient.
    expect(estimateSpin73({ ...TABLE_5, meplatDiameter: 0.3, bandDiameter: 1.06 }).nodes).toEqual(
      estimateSpin73(TABLE_5).nodes,
    );
  });

  it("carries the report's probable errors (Table 1, p. 28)", () => {
    expect(SPIN73_PITCH_DAMPING_PROBABLE_ERRORS.map((e) => [e.mach, e.probableError, e.dataPoints])).toEqual([
      [0.8, 3.0, 78],
      [1.05, 3.0, 78],
      [1.5, 3.0, 63],
      [2.0, 3.0, 63],
    ]);
    expect(SPIN73_MAGNUS_MOMENT_PROBABLE_ERRORS.map((e) => [e.mach, e.probableError, e.dataPoints])).toEqual([
      [0.8, 0.18, 72],
      [0.95, 0.16, 72],
      [1.1, 0.16, 72],
      [1.2, 0.12, 59],
      [1.5, 0.12, 59],
      [2.0, 0.12, 59],
      [2.5, 0.12, 59],
    ]);
  });
});
