// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Reference projectile data through the package.
//
// Expected values are of three kinds: numbers typed here from the tables
// of the reports (R. L. McCoy, BRL Memorandum Reports BRL-MR-3733,
// BRL-MR-3810 and BRL-MR-3476), with the table and round named beside
// them; hand arithmetic from those numbers, written out; and the native
// build, whose output (the Rust example `export_reference_data`, run at
// test time and never stored) the WebAssembly build must reproduce to
// 1e-12 relative.

import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";
import { beforeAll, describe, expect, it } from "vitest";
import {
  type ReferenceProjectileId,
  type Shot,
  InvalidInputError,
  NotAvailableError,
  OpenBallisticsError,
  OutOfRangeError,
  airAt,
  init,
  linearStability,
  referenceData,
  referenceNodeScatterUncertainty,
  referenceProjectiles,
  referenceRepeatShotScatter,
  referenceSpinProperties,
  trajectory,
  units,
} from "../src/index.js";

type Json = number | string | boolean | null | Json[] | { [key: string]: Json };

const REPOSITORY_ROOT = fileURLToPath(new URL("../../../", import.meta.url));

const IDS: readonly ReferenceProjectileId[] = [
  "m118Match",
  "sierra190Matchking",
  "sierra168International",
  "ballM33",
  "apiM8",
  "apitM20BurntTracer",
  "apitM20LiveTracer",
  "ballSs109",
  "ballM855",
  "tracerL110",
  "tracerM856",
];

let native: { [key: string]: Json };

beforeAll(async () => {
  await init();
  const output = execFileSync(
    "cargo",
    ["run", "--quiet", "--package", "openballistics-data", "--example", "export_reference_data"],
    { cwd: REPOSITORY_ROOT, encoding: "utf8", maxBuffer: 64 * 1024 * 1024 },
  );
  native = JSON.parse(output) as { [key: string]: Json };
});

function thrown(f: () => unknown): unknown {
  try {
    f();
  } catch (error) {
    return error;
  }
  throw new Error("expected an error");
}

/**
 * Compares `actual` with the native value recursively: numbers to 1e-12
 * relative (1e-12 absolute within 1e-12 of zero), everything else exactly,
 * including the set of keys and `null`. Returns the count of numbers
 * compared.
 */
function compare(path: string, actual: unknown, expected: Json, failures: string[]): number {
  if (typeof expected === "number") {
    if (typeof actual !== "number") {
      failures.push(`${path}: expected a number, got ${String(actual)}`);
      return 0;
    }
    const scale = Math.max(Math.abs(expected), 1);
    if (!(Math.abs(actual - expected) <= 1e-12 * scale)) {
      failures.push(`${path}: ${actual} differs from native ${expected}`);
    }
    return 1;
  }
  if (Array.isArray(expected)) {
    if (!Array.isArray(actual) || actual.length !== expected.length) {
      failures.push(`${path}: expected an array of ${expected.length}`);
      return 0;
    }
    return expected.reduce<number>((n, e, i) => n + compare(`${path}[${i}]`, actual[i], e, failures), 0);
  }
  if (typeof expected === "object" && expected !== null) {
    if (typeof actual !== "object" || actual === null) {
      failures.push(`${path}: expected an object, got ${String(actual)}`);
      return 0;
    }
    const record = actual as Record<string, unknown>;
    const expectedKeys = Object.keys(expected).sort();
    const actualKeys = Object.keys(record).sort();
    if (JSON.stringify(expectedKeys) !== JSON.stringify(actualKeys)) {
      failures.push(`${path}: keys ${actualKeys.join(",")} differ from native ${expectedKeys.join(",")}`);
      return 0;
    }
    return expectedKeys.reduce((n, key) => n + compare(`${path}.${key}`, record[key], expected[key] as Json, failures), 0);
  }
  if (actual !== expected) failures.push(`${path}: ${String(actual)} differs from native ${String(expected)}`);
  return 0;
}

describe("referenceProjectiles", () => {
  it("lists the ten projectiles of the three reports, one of them in two tracer states", () => {
    const list = referenceProjectiles();
    expect(list.map((p) => p.id)).toEqual(IDS);
    expect(list.map((p) => p.name)).toEqual([
      "M118 Match",
      "190 Grain Sierra Matchking",
      "168 Grain Sierra International",
      "Ball, M33",
      "API, M8",
      "APIT, M20 (Burnt Tracer)",
      "APIT, M20 (Live Tracer)",
      "Ball, SS-109",
      "Ball, M855",
      "Tracer, L110",
      "Tracer, M856",
    ]);
    // Rows of the reports' tables: BRL-MR-3733 Tables 2-4, BRL-MR-3810
    // Tables 2-4 and 8, BRL-MR-3476 Tables 3 and 4.
    expect(list.map((p) => p.rounds)).toEqual([11, 12, 16, 16, 24, 12, 0, 12, 7, 7, 9]);
    expect(list.map((p) => p.tracerDragRounds)).toEqual([0, 0, 0, 0, 0, 0, 14, 0, 0, 0, 0]);
    expect(list.filter((p) => !p.hasCoefficientTables).map((p) => p.id)).toEqual(["apitM20LiveTracer"]);
    expect(list.slice(0, 3).every((p) => p.reportNumber === "BRL-MR-3733")).toBe(true);
    expect(list.slice(3, 7).every((p) => p.reportNumber === "BRL-MR-3810")).toBe(true);
    expect(list.slice(7).every((p) => p.reportNumber === "BRL-MR-3476")).toBe(true);
  });
});

describe("referenceData", () => {
  it("gives the physical characteristics in SI units", () => {
    // BRL-MR-3733 Table 1, 168 Sierra: 7.82 mm, 10.89 g, 1.54 calibres,
    // .722 and 5.38 g cm².
    const data = referenceData("sierra168International");
    expect(data.name).toBe("168 Grain Sierra International");
    expect(data.source.reportNumber).toBe("BRL-MR-3733");
    expect(data.source.year).toBe(1988);
    expect(data.source.dticAccession).toBe("ADA205633");
    expect(data.source.citation).toContain("BRL-MR-3733");
    const p = data.physicalCharacteristics;
    expect(p.referenceDiameter).toBe(0.00782);
    expect(p.mass).toBe(0.01089);
    expect(p.centerOfGravityCalibers).toBe(1.54);
    // 1.54 × 7.82 mm = 12.0428 mm.
    expect(p.centerOfGravityFromBase).toBe(0.0120428);
    expect(p.axialMomentOfInertia).toBe(7.22e-8);
    expect(p.transverseMomentOfInertia).toBe(5.38e-7);
    expect(units.toGramSquareCentimeters(p.axialMomentOfInertia)).toBeCloseTo(0.722, 14);
  });

  it("gives the rounds as printed, with a status for every cell", () => {
    const data = referenceData("sierra168International");
    expect(data.rounds).toHaveLength(16);
    // BRL-MR-3733 Tables 4 and 7, round 12135.
    const round = data.rounds[0]!;
    expect(round.label).toBe("12135");
    expect(round.number).toBe(12135);
    expect(round.earlierFiring).toBe(false);
    expect(round.mach).toBe(2.219);
    expect(round.printedMach).toEqual({ value: 2.219, decimals: 3 });
    expect(round.printedTotalYawDegrees).toEqual({ value: 6.24, decimals: 2 });
    expect(units.toDegrees(round.totalYaw)).toBeCloseTo(6.24, 12);
    expect(round.drag).toEqual({ status: "printed", value: 0.3995, decimals: 4 });
    expect(round.overturningMoment).toEqual({ status: "printed", value: 2.61, decimals: 2 });
    expect(round.liftForce).toEqual({ status: "printed", value: 2.69, decimals: 2 });
    expect(round.fastYawAmplitude).toEqual({ status: "printed", value: 0.0622, decimals: 4 });
    expect(round.slowYawAmplitude).toEqual({ status: "printed", value: 0.0836, decimals: 4 });
    expect(round.fastFrequency).toEqual({ status: "printed", value: 0.0194, decimals: 4 });
    expect(round.slowFrequency).toEqual({ status: "printed", value: 0.0035, decimals: 4 });
    // Printed as λ × 10³ = -.134.
    expect(round.fastDampingRate).toEqual({ status: "printed", value: -0.000134, decimals: 6 });
    expect(round.spin).toEqual({ status: "printed", value: 0.171, decimals: 3 });
    // By hand from the four cells above: K_F² + K_S² = 0.00386884 +
    // 0.00698896 = 0.01085780; (φ′_F K_F² − φ′_S K_S²)/(φ′_F − φ′_S) =
    // 5.0594136e-5/0.0159 = 0.0031820211; δ_e² = 0.0140398211; with
    // C_2 = −4.4 above Mach 1, C_Mα0 = 2.61 + 4.4 × 0.0140398211 = 2.6717752.
    expect(round.meanSquaredYaw).toBeCloseTo(0.0108578, 10);
    expect(round.effectiveSquaredYaw).toBeCloseTo(0.0140398211, 10);
    expect(round.zeroYawOverturningMoment).toBeCloseTo(2.6717752, 7);
    // The K_F of this round has a damaged digit in the scan: noted.
    expect(round.notes).toHaveLength(1);
    expect(round.notes[0]!.table).toBe(7);
    expect(round.notes[0]!.round).toBe("12135");
    // Round 12130: C_Lα is printed as dashes.
    expect(data.rounds[1]!.label).toBe("12130");
    expect(data.rounds[1]!.liftForce).toEqual({ status: "notGiven", value: null, decimals: null });
    expect(data.overturningMomentCubicCoefficient).toEqual({ supersonic: -4.4, subsonic: -4.3 });
    expect(data.yawDragCoefficient).toBeNull();
    expect(data.tracerDragRounds).toEqual([]);
  });

  it("gives illegible cells as illegible, never as values", () => {
    // BRL-MR-3476 Table 6, round 16247: φ′_F cannot be read.
    const data = referenceData("tracerM856");
    const round = data.rounds.find((r) => r.label === "16247")!;
    expect(round.fastFrequency).toEqual({ status: "illegible", value: null, decimals: null });
    expect(round.spin.status).toBe("notGiven");
    expect(round.effectiveSquaredYaw).toBeNull();
    expect(round.zeroYawOverturningMoment).toBeNull();
    expect(round.notes.some((note) => note.text.includes("illegible"))).toBe(true);
    // Pages 12-13 of the report: C_Dδ² = 5.7 (supersonic), 6.4 (subsonic).
    expect(data.yawDragCoefficient).toEqual({ supersonic: 5.7, subsonic: 6.4 });
    expect(data.overturningMomentCubicCoefficient).toBeNull();
    const illegible = IDS.flatMap((id) => referenceData(id).rounds)
      .flatMap((r) => Object.values(r))
      .filter((cell) => typeof cell === "object" && cell !== null && "status" in cell && cell.status === "illegible");
    expect(illegible).toHaveLength(5);
  });

  it("gives the measured nodes with their rounds and yaw treatment", () => {
    const data = referenceData("sierra168International");
    expect(data.repeatShotMachWidth).toBe(0.05);
    const nodes = data.nodes!;
    expect(nodes.overturningMoment).toHaveLength(6);
    expect(nodes.liftForce).toHaveLength(6);
    // Rounds 13941 and 13936, at Mach .703 and .753: exactly the width
    // apart, so one node at Mach (.703 + .753)/2 = .728.
    const lowest = nodes.overturningMoment[0]!;
    expect(lowest.rounds).toEqual(["13941", "13936"]);
    expect(lowest.mach).toBe(0.728);
    expect(lowest.count).toBe(2);
    expect([lowest.lowestMach, lowest.highestMach]).toEqual([0.703, 0.753]);
    expect(lowest.yawReduction).toEqual({ kind: "reducedToZeroYaw", totalYaw: null });
    // Table 4: the two rounds flew at 4.65 and 3.73 degrees.
    expect(units.toDegrees(lowest.largestTotalYaw)).toBeCloseTo(4.65, 12);
    expect(lowest.lowest).toBeLessThanOrEqual(lowest.value);
    expect(lowest.value).toBeLessThanOrEqual(lowest.highest);
    // The top C_Lα node: rounds 12136 and 12135, both 2.69, at Mach 2.202
    // and 2.219 (mean 2.2105).
    const top = nodes.liftForce[5]!;
    expect(top.rounds).toEqual(["12136", "12135"]);
    expect(top.mach).toBe(2.2105);
    expect(top.value).toBe(2.69);
    expect(top.yawReduction.kind).toBe("noSignificantYawDependenceReported");

    const m33 = referenceData("ballM33").nodes!;
    expect([m33.overturningMoment.length, m33.liftForce.length]).toEqual([10, 9]);
    const reduction = m33.overturningMoment[0]!.yawReduction;
    expect(reduction.kind).toBe("rangeValuesBelow");
    expect(units.toDegrees(reduction.totalYaw!)).toBeCloseTo(6, 12);
    // No node of the caliber .50 projectiles holds a round at or above
    // the limit; BRL-MR-3810 Table 3 has rounds at 5.00 degrees (18926)
    // and 7.34 degrees (18930) and none between.
    const m8 = referenceData("apiM8");
    const yaws = m8.rounds.map((r) => r.printedTotalYawDegrees.value).sort((a, b) => a - b);
    expect(yaws.filter((yaw) => yaw > 5 && yaw < 7.34)).toEqual([]);
    expect(yaws).toContain(5);
    expect(yaws).toContain(7.34);
    const largest = Math.max(...m8.nodes!.liftForce.map((node) => units.toDegrees(node.largestTotalYaw)));
    expect(largest).toBeCloseTo(5, 12);
  });

  it("gives the tracer-on drag rounds and no nodes for the live tracer", () => {
    // BRL-MR-3810 Table 8: 14 rows; first row 30461, Mach 2.502, 0.31
    // degrees, C_D(R) .2748, C_D0 .274; round 17089 has a star for its yaw.
    const data = referenceData("apitM20LiveTracer");
    expect(data.rounds).toEqual([]);
    expect(data.nodes).toBeNull();
    expect(data.tracerDragRounds).toHaveLength(14);
    const first = data.tracerDragRounds[0]!;
    expect(first.label).toBe("30461");
    expect(first.mach).toBe(2.502);
    expect(first.printedTotalYawDegrees).toEqual({ value: 0.31, decimals: 2 });
    expect(first.rangeDrag).toEqual({ value: 0.2748, decimals: 4 });
    expect(first.zeroYawDrag).toEqual({ value: 0.274, decimals: 3 });
    const starred = data.tracerDragRounds.find((r) => r.label === "17089")!;
    expect(starred.totalYaw).toBeNull();
    expect(starred.printedTotalYawDegrees).toBeNull();
  });

  it("rejects an unknown identifier", () => {
    const error = thrown(() => referenceData("m118" as ReferenceProjectileId));
    expect(error).toBeInstanceOf(InvalidInputError);
    expect((error as InvalidInputError).kind).toBe("InvalidInput");
    expect((error as InvalidInputError).message).toContain("m118Match");
    expect(thrown(() => referenceData(7 as unknown as ReferenceProjectileId))).toBeInstanceOf(InvalidInputError);
  });
});

describe("referenceSpinProperties", () => {
  const twist = { length: units.fromInches(15), direction: "right" } as const;

  it("gives the measured mass properties and the two tables", () => {
    // BRL-MR-3810 Table 1, Ball M33: 12.95 mm, 42.02 g, 7.85 and
    // 74.5 g cm².
    const spin = referenceSpinProperties("ballM33", twist);
    expect(spin.mass).toBe(0.04202);
    expect(spin.diameter).toBe(0.01295);
    expect(spin.axialMomentOfInertia).toBe(7.85e-7);
    expect(spin.transverseMomentOfInertia).toBe(7.45e-6);
    expect(spin.twist).toEqual(twist);
    expect(spin.overturningMoment.interpolation).toBe("linear");
    expect(spin.liftForce.interpolation).toBe("linear");
    expect(spin.overturningMoment.points).toHaveLength(10);
    expect(spin.liftForce.points).toHaveLength(9);
    expect(Object.keys(spin).sort()).toEqual(
      ["axialMomentOfInertia", "diameter", "liftForce", "mass", "overturningMoment", "transverseMomentOfInertia", "twist"],
    );
    expect(spin.overturningMoment.points).toEqual(
      referenceData("ballM33").nodes!.overturningMoment.map((node) => [node.mach, node.value]),
    );
  });

  it("reproduces the launch gyroscopic stability factor the report states", () => {
    // BRL-MR-3810, p. 4: S_g = 1.8 for the Ball M33 from a 15 inch twist
    // at 2950 ft/s in the sea-level standard atmosphere. By hand: the
    // twist is 381/12.95 = 29.4208 calibres per turn, so p d/V = 0.213562
    // and P = (7.85/74.5) × 0.213562 = 0.0225028; M = ρ π d⁵ C_Mα/(8 I_y)
    // = 2.35173e-5 C_Mα with ρ = 1.2250 kg/m³; at the launch Mach number
    // 2.6423, between the nodes (2.5795, 3.04) and (2.653, 3.01),
    // C_Mα = 3.01437; S_g = P²/(4M) = 1.7858.
    const spin = referenceSpinProperties("ballM33", twist);
    const air = airAt({ kind: "standard" }, 0);
    const speed = units.fromFeetPerSecond(2950);
    const mach = speed / air.speedOfSound;
    expect(mach).toBeCloseTo(2.6423, 4);
    const [[m0, c0], [m1, c1]] = spin.overturningMoment.points.slice(8) as [[number, number], [number, number]];
    expect([m0, c0, m1, c1]).toEqual([2.5795, 3.04, 2.653, 3.01]);
    const overturningMoment = c0 + ((c1 - c0) * (mach - m0)) / (m1 - m0);
    expect(overturningMoment).toBeCloseTo(3.01437, 5);
    // The other coefficients do not enter S_g; they are the printed
    // values of round 18924 (Table 2), near the launch Mach number.
    const stability = linearStability(
      spin,
      { drag: 0.2971, liftForce: 2.41, overturningMoment, pitchDamping: -6.4, magnusMoment: 0.15 },
      air.density,
      speed,
      (2 * Math.PI * speed) / twist.length,
    );
    expect(stability.gyroscopicStability).toBeCloseTo(1.7858, 4);
    expect(stability.gyroscopicStability.toFixed(1)).toBe("1.8");
  });

  it("runs no trajectory model without the caller's spin damping", () => {
    const spin = referenceSpinProperties("sierra168International", { length: units.fromInches(12), direction: "right" });
    const shot = (velocity: number, withSpinDamping: boolean): Shot => ({
      projectile: {
        // The drag model and the spin damping coefficient are the
        // caller's: illustrative here, not measurements of the bullet.
        drag: { kind: "g7" },
        mass: spin.mass,
        diameter: spin.diameter,
        formFactor: 1,
        spin: withSpinDamping ? { ...spin, spinDamping: { points: [[0, -0.01], [3, -0.01]] } } : spin,
      },
      atmosphere: { kind: "standard" },
      muzzleVelocity: units.fromFeetPerSecond(velocity),
      model: { kind: "modifiedPointMass", yawOfRepose: "classical" },
    });
    const missing = thrown(() => trajectory(shot(2300, false), [100]));
    expect(missing).toBeInstanceOf(InvalidInputError);
    expect((missing as InvalidInputError).kind).toBe("MissingProjectileData");
    const points = trajectory(shot(2300, true), [100, 300]);
    expect(points).toHaveLength(2);
    // A right-hand twist drifts to the right.
    expect(points.every((p) => p.windage > 0 && p.gyroscopicStability! > 1)).toBe(true);
    // 2570 ft/s is Mach 2.30, above the highest node (Mach 2.2105 for
    // C_Lα): the tables are not extrapolated.
    expect(thrown(() => trajectory(shot(2570, true), [100]))).toBeInstanceOf(OutOfRangeError);
  });

  it("reports what the reports do not give", () => {
    const error = thrown(() => referenceSpinProperties("apitM20LiveTracer", twist));
    // The input is valid; the data do not exist.
    expect(error).toBeInstanceOf(NotAvailableError);
    expect(error).toBeInstanceOf(OpenBallisticsError);
    expect(error).not.toBeInstanceOf(InvalidInputError);
    expect((error as NotAvailableError).name).toBe("NotAvailableError");
    const details = (error as NotAvailableError).details;
    expect(details.kind).toBe("ReferenceDataNotAvailable");
    if (details.kind === "ReferenceDataNotAvailable") {
      expect(details.projectile).toBe("APIT, M20 (Live Tracer)");
      expect(details.quantity.length).toBeGreaterThan(0);
      expect(details.reason.length).toBeGreaterThan(0);
    }
    const badTwist = thrown(() => referenceSpinProperties("ballM33", { length: 0, direction: "right" }));
    expect((badTwist as InvalidInputError).kind).toBe("InvalidParameter");
    expect(
      thrown(() => referenceSpinProperties("ballM33", { length: 0.3, direction: "clockwise" as "right" })),
    ).toBeInstanceOf(InvalidInputError);
  });
});

describe("agreement with the native build", () => {
  it("reproduces the list, every data object and the spin properties", () => {
    const failures: string[] = [];
    let numbers = compare("projectiles", referenceProjectiles(), native["projectiles"]!, failures);
    const data = native["data"] as { [key: string]: Json };
    const spins = native["spinProperties"] as { [key: string]: Json };
    expect(Object.keys(data).sort()).toEqual([...IDS].sort());
    for (const id of IDS) {
      numbers += compare(`data.${id}`, referenceData(id), data[id]!, failures);
      if (id === "apitM20LiveTracer") {
        expect(spins[id]).toBeUndefined();
        continue;
      }
      // The same twist as the native program.
      const spin = referenceSpinProperties(id, { length: 0.254, direction: "right" });
      numbers += compare(`spinProperties.${id}`, spin, spins[id]!, failures);
    }
    expect(failures).toEqual([]);
    expect(numbers).toBeGreaterThan(5000);
  });

  it("reproduces the repeat-shot scatter and the node scatter uncertainty", () => {
    const scatter = native["scatter"] as { [id: string]: { [coefficient: string]: { [key: string]: Json } } };
    const failures: string[] = [];
    let numbers = 0;
    let unavailable = 0;
    for (const id of IDS) {
      for (const coefficient of ["overturningMoment", "liftForce"] as const) {
        const expected = scatter[id]![coefficient]!;
        if (expected["repeatShotScatter"] === null) {
          unavailable++;
          expect(thrown(() => referenceRepeatShotScatter(id, coefficient))).toBeInstanceOf(NotAvailableError);
        } else {
          numbers += compare(
            `scatter.${id}.${coefficient}.repeat`,
            referenceRepeatShotScatter(id, coefficient),
            expected["repeatShotScatter"]!,
            failures,
          );
        }
        if (expected["nodeScatterUncertainty"] === null) {
          expect(thrown(() => referenceNodeScatterUncertainty(id, coefficient, 0.05))).toBeInstanceOf(
            NotAvailableError,
          );
        } else {
          numbers += compare(
            `scatter.${id}.${coefficient}.nodes`,
            referenceNodeScatterUncertainty(id, coefficient, 0.05),
            expected["nodeScatterUncertainty"]!,
            failures,
          );
        }
      }
    }
    expect(failures).toEqual([]);
    expect(numbers).toBeGreaterThan(200);
    // The live-tracer projectile (two coefficients) and the lift of the
    // Ball M855 and of the Tracer L110, where no node has two rounds.
    expect(unavailable).toBe(4);
  });

  it("takes a node scatter uncertainty in an analysis and rejects what the data do not hold", () => {
    // Ball M33, C_Mα, as printed: nodes of the rounds (4.42, 4.39),
    // (4.24, 4.19, 4.04), (3.70, 3.69), (3.39, 3.40) and (3.07, 3.01) give
    // sums of squares 0.00045, 0.0216667, 0.00005, 0.00005 and 0.0018 with
    // 6 degrees of freedom: √(0.0240167/6) = 0.06327.
    const m33 = referenceRepeatShotScatter("ballM33", "overturningMoment");
    expect(m33.degreesOfFreedom).toBe(6);
    expect(m33.nodes).toBe(5);
    expect(m33.rounds).toBe(11);
    expect(Math.abs(m33.standardDeviation - 0.06327)).toBeLessThan(5e-6);
    const uncertainty = referenceNodeScatterUncertainty("ballM33", "overturningMoment", m33.standardDeviation);
    expect(uncertainty.scale).toBe("absolute");
    expect(uncertainty.acrossMach).toBe("independent");
    expect(uncertainty.deviate).toEqual({ kind: "normal" });
    // The knots are the Mach numbers of the table's nodes.
    const spin = referenceSpinProperties("ballM33", { length: 0.381, direction: "right" });
    const knots = uncertainty.profile as readonly (readonly [number, number])[];
    expect(knots.map(([mach]) => mach)).toEqual(spin.overturningMoment.points.map(([mach]) => mach));
    expect(thrown(() => referenceRepeatShotScatter("ballM33", "spinDamping"))).toBeInstanceOf(InvalidInputError);
    expect(thrown(() => referenceNodeScatterUncertainty("ballM33", "liftForce", 0))).toBeInstanceOf(InvalidInputError);
    expect(thrown(() => referenceNodeScatterUncertainty("ballM33", "liftForce", Number.NaN))).toBeInstanceOf(
      InvalidInputError,
    );
  });

  it("reproduces a trajectory computed with the reference spin properties", () => {
    // The same shot as the native program: the caller's own (illustrative)
    // spin damping table and G7 drag with a form factor of 1.05.
    const spin = referenceSpinProperties("sierra168International", { length: 0.28, direction: "left" });
    const points = trajectory(
      {
        projectile: {
          drag: { kind: "g7" },
          mass: spin.mass,
          diameter: spin.diameter,
          formFactor: 1.05,
          spin: { ...spin, spinDamping: { points: [[0, -0.012], [3, -0.009]] } },
        },
        atmosphere: { kind: "standard" },
        muzzleVelocity: 720,
        model: { kind: "modifiedPointMass", yawOfRepose: "classical" },
      },
      [0, 100, 200, 300, 400, 500],
    ).map((p) => ({
      range: p.range,
      height: p.height,
      windage: p.windage,
      mach: p.mach,
      time: p.time,
      gyroscopicStability: p.gyroscopicStability ?? null,
    }));
    const failures: string[] = [];
    const numbers = compare("trajectory", points, native["trajectory"]!, failures);
    expect(failures).toEqual([]);
    expect(numbers).toBe(36);
    // A left-hand twist drifts to the left.
    expect(points[5]!.windage).toBeLessThan(0);
  });
});
