// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Mass properties from geometry through the package. Expected values are
// closed forms worked out here, or printed in R. L. McCoy, "MC DRAG" - A
// Computer Program for Estimating the Drag Coefficients of Projectiles,
// BRL Technical Report ARBRL-TR-02293 (1981).

import { beforeAll, describe, expect, it } from "vitest";
import {
  type Body,
  type Profile,
  type ProjectileGeometry,
  InvalidInputError,
  init,
  massProperties,
  profileFromGeometry,
  radiusAheadOf,
  radiusAt,
  units,
} from "../src/index.js";

beforeAll(() => init());

const rel = (actual: number, expected: number): number => Math.abs((actual - expected) / expected);

function thrown(f: () => unknown): unknown {
  try {
    f();
  } catch (error) {
    return error;
  }
  throw new Error("expected an error");
}

const cylinder = (from: number, to: number, radius: number): Profile => ({
  start: { x: from, radius },
  segments: [{ kind: "line", x: to, radius }],
});

describe("massProperties", () => {
  it("gives the closed form of a solid cylinder", () => {
    // m = ρπr²h, centre of gravity at mid-length, I_x = m r²/2,
    // I_y = m (3r² + h²)/12.
    const [r, h, density] = [0.004, 0.03, 8900];
    const p = massProperties({ profile: cylinder(0.01, 0.01 + h, r), density });
    const mass = density * Math.PI * r * r * h;
    expect(rel(p.mass, mass)).toBeLessThan(1e-14);
    expect(rel(p.volume, Math.PI * r * r * h)).toBeLessThan(1e-14);
    expect(rel(p.centerOfGravity, 0.01 + h / 2)).toBeLessThan(1e-14);
    expect(rel(p.centerOfGravityFromBase, h / 2)).toBeLessThan(1e-14);
    expect(rel(p.axialMomentOfInertia, (mass * r * r) / 2)).toBeLessThan(1e-14);
    expect(rel(p.transverseMomentOfInertia, (mass * (3 * r * r + h * h)) / 12)).toBeLessThan(1e-14);
  });

  it("gives the closed form of a sphere built from arcs", () => {
    // Radius R: m = 4πR³ρ/3, I = 2mR²/5 about every diameter.
    const R = 0.01;
    const sphere: Profile = {
      start: { x: 0, radius: 0 },
      segments: [
        { kind: "tangentOgive", x: R, radius: R },
        { kind: "arc", x: 2 * R, radius: 0, arcRadius: R, curvature: "convex" },
      ],
    };
    const p = massProperties({ profile: sphere, density: 7850 });
    const mass = (7850 * 4 * Math.PI * R ** 3) / 3;
    expect(rel(p.mass, mass)).toBeLessThan(1e-14);
    expect(rel(p.centerOfGravity, R)).toBeLessThan(1e-14);
    expect(rel(p.axialMomentOfInertia, 0.4 * mass * R * R)).toBeLessThan(1e-14);
    expect(rel(p.transverseMomentOfInertia, 0.4 * mass * R * R)).toBeLessThan(1e-14);
  });

  it("superposes a core, a tip spanning jacket and core, and a cavity", () => {
    // Jacket r = 1 on [0, 10]; core r = 0.8 on [4, 10]; tip r = 0.5 on
    // [0, 6]; cavity r = 0.2 on [9, 10] (inside the core). Signed
    // cylinders: jacket; core − jacket; tip − jacket on [0, 4]; tip − core
    // on [4, 6]; −core on the cavity.
    const [jacket, core, tip] = [8900, 11340, 1100];
    const body: Body = {
      profile: cylinder(0, 10, 1),
      density: jacket,
      regions: [
        { profile: cylinder(4, 10, 0.8), density: core },
        { profile: cylinder(0, 6, 0.5), density: tip },
        { profile: cylinder(9, 10, 0.2) },
      ],
    };
    const parts = [
      { a: 0, b: 10, r: 1, rho: jacket },
      { a: 4, b: 10, r: 0.8, rho: core - jacket },
      { a: 0, b: 4, r: 0.5, rho: tip - jacket },
      { a: 4, b: 6, r: 0.5, rho: tip - core },
      { a: 9, b: 10, r: 0.2, rho: -core },
    ].map((c) => ({ ...c, mass: c.rho * Math.PI * c.r * c.r * (c.b - c.a), mid: (c.a + c.b) / 2 }));
    const mass = parts.reduce((sum, c) => sum + c.mass, 0);
    const center = parts.reduce((sum, c) => sum + c.mass * c.mid, 0) / mass;
    const axial = parts.reduce((sum, c) => sum + (c.mass * c.r * c.r) / 2, 0);
    const transverse = parts.reduce(
      (sum, c) => sum + c.mass * ((3 * c.r * c.r + (c.b - c.a) ** 2) / 12 + (c.mid - center) ** 2),
      0,
    );
    const p = massProperties(body);
    expect(rel(p.mass, mass)).toBeLessThan(1e-13);
    expect(rel(p.centerOfGravity, center)).toBeLessThan(1e-13);
    expect(rel(p.axialMomentOfInertia, axial)).toBeLessThan(1e-13);
    expect(rel(p.transverseMomentOfInertia, transverse)).toBeLessThan(1e-13);
    expect(rel(p.volume, Math.PI * (10 - 0.04))).toBeLessThan(1e-13);
  });

  it("takes an insert inside a cavity, in the order given", () => {
    // Cylinder r = 1 on [0, 10]; a cavity r = 0.5 on [6, 10] open to the
    // base; a plug r = 0.3 on [8, 10] seated in the cavity, which displaces
    // nothing. Signed cylinders: body; −body on the cavity; +plug.
    const [density, plug] = [8900, 1100];
    const body: Body = {
      profile: cylinder(0, 10, 1),
      density,
      regions: [{ profile: cylinder(6, 10, 0.5) }, { profile: cylinder(8, 10, 0.3), density: plug }],
    };
    const parts = [
      { a: 0, b: 10, r: 1, rho: density },
      { a: 6, b: 10, r: 0.5, rho: -density },
      { a: 8, b: 10, r: 0.3, rho: plug },
    ].map((c) => ({ ...c, mass: c.rho * Math.PI * c.r * c.r * (c.b - c.a), mid: (c.a + c.b) / 2 }));
    const mass = parts.reduce((sum, c) => sum + c.mass, 0);
    const center = parts.reduce((sum, c) => sum + c.mass * c.mid, 0) / mass;
    const axial = parts.reduce((sum, c) => sum + (c.mass * c.r * c.r) / 2, 0);
    const transverse = parts.reduce(
      (sum, c) => sum + c.mass * ((3 * c.r * c.r + (c.b - c.a) ** 2) / 12 + (c.mid - center) ** 2),
      0,
    );
    const p = massProperties(body);
    expect(rel(p.mass, mass)).toBeLessThan(1e-13);
    expect(rel(p.centerOfGravity, center)).toBeLessThan(1e-13);
    expect(rel(p.axialMomentOfInertia, axial)).toBeLessThan(1e-13);
    expect(rel(p.transverseMomentOfInertia, transverse)).toBeLessThan(1e-13);
    expect(rel(p.volume, Math.PI * (10 - 0.25 * 4 + 0.09 * 2))).toBeLessThan(1e-13);

    // At run time an explicit undefined or null density is a cavity too.
    const regions = body.regions!;
    const withUndefined = massProperties({
      ...body,
      regions: [{ profile: regions[0]!.profile, density: undefined }, regions[1]!],
    } as unknown as Body);
    expect(withUndefined).toEqual(p);
    const withNull = massProperties({
      ...body,
      regions: [{ profile: regions[0]!.profile, density: null }, regions[1]!],
    } as unknown as Body);
    expect(withNull).toEqual(p);

    // The plug cannot come before the cavity that is to contain it.
    const reversed = thrown(() => massProperties({ ...body, regions: [regions[1]!, regions[0]!] }));
    expect((reversed as InvalidInputError).kind).toBe("RegionNotNested");
  });

  it("refuses a region that is not inside the body", () => {
    const outer = cylinder(0, 10, 1);
    const beyond = thrown(() =>
      massProperties({ profile: outer, density: 1, regions: [{ profile: cylinder(8, 11, 0.5), density: 2 }] }),
    );
    expect(beyond).toBeInstanceOf(InvalidInputError);
    const details = (beyond as InvalidInputError).details;
    if (details.kind !== "RegionNotNested") throw new Error(`wrong kind ${details.kind}`);
    expect(details.axialPosition).toBe(11);
    expect(details.reason.length).toBeGreaterThan(0);
    // A tip wider than the core it enters.
    const wide = thrown(() =>
      massProperties({
        profile: outer,
        density: 8900,
        regions: [
          { profile: cylinder(4, 10, 0.8), density: 11340 },
          { profile: cylinder(0, 6, 0.9), density: 1100 },
        ],
      }),
    );
    expect((wide as InvalidInputError).kind).toBe("RegionNotNested");
  });

  it("throws typed errors for a bad profile, density or object", () => {
    const negative = thrown(() =>
      massProperties({
        profile: { start: { x: 0, radius: 0.1 }, segments: [{ kind: "line", x: 1, radius: -0.1 }] },
        density: 1,
      }),
    );
    expect(negative).toBeInstanceOf(InvalidInputError);
    const details = (negative as InvalidInputError).details;
    if (details.kind !== "InvalidParameter") throw new Error(`wrong kind ${details.kind}`);
    expect(details.parameter).toBe("profile radius");
    expect(details.value).toBe(-0.1);

    const density = thrown(() => massProperties({ profile: cylinder(0, 1, 1), density: 0 }));
    expect((density as InvalidInputError).kind).toBe("InvalidParameter");
    const hollow = thrown(() =>
      massProperties({ profile: cylinder(0, 1, 1), density: 1, regions: [{ profile: cylinder(0, 1, 1) }] }),
    );
    expect((hollow as InvalidInputError).kind).toBe("InvalidParameter");
    const unknown = thrown(() =>
      massProperties({ profile: cylinder(0, 1, 1), density: 1, mass: 2 } as unknown as Body),
    );
    expect((unknown as InvalidInputError).kind).toBe("InvalidInput");
    const kind = thrown(() =>
      massProperties({
        profile: { start: { x: 0, radius: 0 }, segments: [{ kind: "spline", x: 1, radius: 1 }] },
        density: 1,
      } as unknown as Body),
    );
    expect((kind as InvalidInputError).kind).toBe("InvalidInput");
  });
});

describe("radiusAt", () => {
  // A hemispherical nose of radius 5 mm on a cylinder, stepping down to
  // 4 mm at x = 20 mm.
  const profile: Profile = {
    start: { x: 0, radius: 0 },
    segments: [
      { kind: "tangentOgive", x: 0.005, radius: 0.005 },
      { kind: "line", x: 0.02, radius: 0.005 },
      { kind: "line", x: 0.02, radius: 0.004 },
      { kind: "line", x: 0.03, radius: 0.004 },
    ],
  };

  it("follows the profile", () => {
    // On the hemisphere r = √(x (2R − x)), also right next to the tip.
    for (const x of [1e-12, 1e-6, 0.001, 0.004]) {
      expect(rel(radiusAt(profile, x)!, Math.sqrt(x * (0.01 - x)))).toBeLessThan(1e-14);
    }
    expect(radiusAt(profile, 0)).toBe(0);
    expect(radiusAt(profile, 0.01)).toBe(0.005);
    expect(radiusAt(profile, 0.025)).toBe(0.004);
    expect(radiusAt(profile, 0.03)).toBe(0.004);
  });

  it("gives the base side of a step, and radiusAheadOf the nose side", () => {
    expect(radiusAt(profile, 0.02)).toBe(0.004);
    expect(radiusAheadOf(profile, 0.02)).toBe(0.005);
    expect(radiusAheadOf(profile, 0.01)).toBe(radiusAt(profile, 0.01));
  });

  it("is undefined outside the profile and throws for a bad profile", () => {
    expect(radiusAt(profile, -0.001)).toBeUndefined();
    expect(radiusAt(profile, 0.031)).toBeUndefined();
    expect(radiusAheadOf(profile, 0.031)).toBeUndefined();
    const bad = thrown(() => radiusAt({ start: { x: 0, radius: 0 }, segments: [] }, 0));
    expect(bad).toBeInstanceOf(InvalidInputError);
  });

  it("lets a tip follow the jacket", () => {
    // The tip's surface is the jacket's own arc, so it ends on the jacket
    // at radiusAt(jacket, x) and the body is accepted.
    const jacket: Profile = {
      start: { x: 0, radius: 0 },
      segments: [
        { kind: "arc", x: 0.021, radius: 0.00391, arcRadius: 0.11, curvature: "convex" },
        { kind: "line", x: 0.03, radius: 0.00391 },
      ],
    };
    const tipBase = radiusAt(jacket, 0.005)!;
    const tip: Profile = {
      start: { x: 0, radius: 0 },
      segments: [
        { kind: "arc", x: 0.005, radius: tipBase, arcRadius: 0.11, curvature: "convex" },
        { kind: "line", x: 0.005, radius: 0.0006 },
        { kind: "line", x: 0.007, radius: 0.0006 },
      ],
    };
    const solid = massProperties({ profile: jacket, density: 8900 });
    const tipped = massProperties({ profile: jacket, density: 8900, regions: [{ profile: tip, density: 1100 }] });
    expect(tipped.volume).toBeCloseTo(solid.volume, 18);
    expect(tipped.mass).toBeLessThan(solid.mass);
    expect(tipped.centerOfGravity).toBeGreaterThan(solid.centerOfGravity);
  });
});

describe("profileFromGeometry", () => {
  // ARBRL-TR-02293, pp. 26-27: the 5.56 mm BRL-1.
  const BRL1: ProjectileGeometry = {
    referenceDiameter: units.fromMillimeters(5.69),
    totalLength: 5.48,
    noseLength: 3.0,
    headshape: 0.5,
    boundaryLayer: "laminarTurbulent",
    boattailLength: 1.0,
    baseDiameter: 0.754,
  };

  it("builds the report's BRL-1 ogive", () => {
    const d = BRL1.referenceDiameter;
    const profile = profileFromGeometry(BRL1);
    expect(profile.start).toEqual({ x: 0, radius: 0 });
    expect(profile.segments.length).toBe(3);
    const nose = profile.segments[0]!;
    if (nose.kind !== "arc") throw new Error("expected an arc");
    // No meplat: R = (L_N² + 1/4)/(R_T/R) = 9.25/0.5 = 18.5 calibres. The
    // report's sketch prints 18.55 with R_T/R rounded to 0.50, which
    // allows 9.25/0.505 to 9.25/0.495.
    expect(rel(nose.arcRadius / d, 18.5)).toBeLessThan(1e-14);
    expect(nose.curvature).toBe("convex");
    expect(18.55).toBeGreaterThan(9.25 / 0.505);
    expect(18.55).toBeLessThan(9.25 / 0.495);
    const base = profile.segments[2]!;
    expect(rel(base.x / d, 5.48)).toBeLessThan(1e-14);
    expect(rel(base.radius / d, 0.377)).toBeLessThan(1e-14);
  });

  it("returns a profile that massProperties accepts", () => {
    const profile = profileFromGeometry(BRL1);
    const p = massProperties({ profile, density: 8900 });
    // The body is shorter than its enclosing cylinder and longer than its
    // cylinder section alone (1.48 calibres).
    const d = BRL1.referenceDiameter;
    const enclosing = (8900 * Math.PI * d ** 3 * 5.48) / 4;
    expect(p.mass).toBeLessThan(enclosing);
    expect(p.mass).toBeGreaterThan((enclosing * 1.48) / 5.48);
    expect(p.centerOfGravity + p.centerOfGravityFromBase).toBeCloseTo(5.48 * d, 15);
  });

  it("makes a cone for headshape 0 and refuses a rotating band", () => {
    const cone = profileFromGeometry({ ...BRL1, headshape: 0 });
    expect(cone.segments[0]!.kind).toBe("line");
    const banded = thrown(() => profileFromGeometry({ ...BRL1, bandDiameter: 1.02 }));
    expect(banded).toBeInstanceOf(InvalidInputError);
    const details = (banded as InvalidInputError).details;
    if (details.kind !== "InvalidParameter") throw new Error(`wrong kind ${details.kind}`);
    expect(details.parameter).toBe("band diameter");
  });
});
