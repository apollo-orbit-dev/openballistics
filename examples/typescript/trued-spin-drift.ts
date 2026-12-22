// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Truing the spin drift of a bullet whose lift force and overturning
// moment coefficients are borrowed: fitting one correction of their ratio
// to observed windages, and what such observations can and cannot
// determine.
//
// Windage determines one number only: a factor on (I_x p / (m d)) ·
// C_La / C_Ma along the flight. It cannot tell an error of the lift force
// coefficient from one of the overturning moment coefficient, of the
// centre of gravity, of the axial moment of inertia, of the twist or of
// the spin damping. This example puts the correction on the lift force
// table; that is its choice, not something the fit finds. The twist, the
// moments of inertia, the spin damping, the Magnus coefficients, the cant
// and the drag are taken as given, and their errors go into the fitted
// number.
//
// EVERY INPUT BELOW IS ILLUSTRATIVE. The bullet is the made-up .308 inch
// boattailed match bullet of the `borrowed-coefficients` example (its
// dimensions, mass properties, G7 drag with a form factor of 1, twist and
// muzzle velocity are not measurements of any real bullet), with:
//
// - overturning moment and lift force borrowed from the 168 Grain Sierra
//   International of R. L. McCoy, "The Aerodynamic Characteristics of
//   7.62mm Match Bullets", BRL Memorandum Report BRL-MR-3733 (1988);
// - spin damping, Magnus force and Magnus moment estimated by SPIN-73
//   (R. H. Whyte, Picatinny Arsenal Technical Report 4588, 1973);
// - the site (latitude 45 degrees, firing north) and the elevation.
//
// THE "OBSERVED" WINDAGES ARE SYNTHETIC. No rifle was fired. They are the
// model's own windages for a stated "true" bullet whose lift force
// coefficient is 15 % above the borrowed table, with a stated zero offset
// and crosswinds, plus errors of a stated size from a small deterministic
// generator (written out below so that the Rust version of this example
// uses the same numbers). The example therefore shows what the fit does
// with data of a given quality. It shows nothing about the accuracy of
// the model or of the borrowed coefficients.
//
// The precision assumed for the fit that succeeds (windages good to 10 mm
// at every range, the mean crosswind of each string known to 0.1 m/s,
// nine strings in independent wind) is optimistic. The example first
// shows one string of more ordinary quality, which is refused.
//
// Run with `node trued-spin-drift.ts` (Node 22.18 or later).

import {
  type CoefficientOrigins,
  type CoefficientTerm,
  type ExpectedPrecision,
  type Observation,
  type OwnProjectile,
  type ReferenceProjectileId,
  type Shot,
  type Spin73Coefficient,
  type Spin73Geometry,
  type SpinProperties,
  type TruingConfiguration,
  type TruingSettings,
  borrowCoefficients,
  borrowedNodeScatterUncertainties,
  coefficientOrigins,
  correctedSpinProperties,
  expectedTruingPrecision,
  fitTruing,
  init,
  monteCarlo,
  referenceRepeatShotScatter,
  spin73CoefficientTable,
  trajectory,
  truedCoefficientUncertainties,
  units,
  zero,
} from "openballistics";

await init();

/** The distances of the observations, m. */
const DISTANCES = [100, 200, 300, 400, 500, 600, 700, 800];

// The deterministic generator of the synthetic errors: a linear
// congruential generator on 32 bits, and an approximately normal deviate
// as the sum of twelve of its uniform numbers minus six (mean 0, standard
// deviation 1). It is here only so that the Rust and the TypeScript
// version of this example print the same numbers.
let state = 12345;
function uniform(): number {
  state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
  return state / 4294967296;
}
function normal(): number {
  let sum = 0;
  for (let i = 0; i < 12; i++) sum += uniform();
  return sum - 6;
}

function printOrigins(origins: CoefficientOrigins): void {
  console.log(`    borrowed:  ${origins.borrowed.join(", ") || "none"}`);
  console.log(`    estimated: ${origins.estimated.join(", ") || "none"}`);
  console.log(`    fitted:    ${(origins.fitted ?? []).join(", ") || "none"}`);
}

// ILLUSTRATIVE bullet, as in the `borrowed-coefficients` example.
const diameter = units.fromInches(0.308);
const own: OwnProjectile = {
  geometry: {
    referenceDiameter: diameter,
    totalLength: 4.0,
    noseLength: 2.25,
    headshape: 0.95,
    boundaryLayer: "laminarTurbulent",
    meplatDiameter: 0.22,
    boattailLength: 0.55,
    baseDiameter: 0.78,
  },
  centerOfGravityFromBase: 1.6 * diameter,
};
const id: ReferenceProjectileId = "sierra168International";
const borrowed = borrowCoefficients(id, own);
const spin73: Spin73Geometry = {
  referenceDiameter: diameter,
  totalLength: own.geometry.totalLength,
  noseLength: own.geometry.noseLength,
  centerOfGravity: own.geometry.totalLength - own.centerOfGravityFromBase / diameter,
  boattailLength: 0.55,
  meplatDiameter: 0.22,
};
const table = (coefficient: Spin73Coefficient) =>
  spin73CoefficientTable(spin73, coefficient, { machRange: [0.8, 2.5], interpolation: "linear" });
const mass = units.fromGrains(175);
const spin: SpinProperties = {
  mass,
  diameter,
  axialMomentOfInertia: 0.72e-7,
  transverseMomentOfInertia: 7.2e-7,
  twist: { length: units.fromInches(12), direction: "right" },
  liftForce: borrowed.liftForce,
  overturningMoment: borrowed.overturningMoment,
  spinDamping: table("spinDamping"),
  magnusForce: table("magnusForce"),
  magnusMoment: table("magnusMoment"),
};

// The shot of this example with the given spin properties: ILLUSTRATIVE
// drag (G7, form factor 1), muzzle velocity (2300 ft/s, inside the
// borrowed tables), elevation (8 mrad) and site.
const withoutRotation = (properties: SpinProperties): Shot => ({
  projectile: { drag: { kind: "g7" }, mass, diameter, formFactor: 1, spin: properties },
  atmosphere: { kind: "standard" },
  muzzleVelocity: units.fromFeetPerSecond(2300),
  elevation: units.fromMilliradians(8),
  model: { kind: "modifiedPointMass", yawOfRepose: "lieskeReiter" },
});
const shotWith = (properties: SpinProperties): Shot => ({
  ...withoutRotation(properties),
  earthRotation: { latitude: units.fromDegrees(45), azimuth: units.fromDegrees(0) },
});
const crosswind = (speed: number) => ({ kind: "constant", crossrange: speed }) as const;
const windageAt = (shot: Shot, distance: number): number => trajectory(shot, [distance])[0]!.windage;

const shot = shotWith(spin);
console.log("Illustrative .308 inch bullet (not a real one), coefficients borrowed from:");
console.log(`  ${borrowed.referenceName}`);
console.log("  the tables as given:");
printOrigins(coefficientOrigins(shot));

// What the windage of this shot is made of, at 800 m.
const noRotation = withoutRotation(spin);
const drift = windageAt(noRotation, 800);
const windEffect = windageAt({ ...noRotation, wind: crosswind(1) }, 800) - drift;
const coriolis = windageAt(shot, 800) - drift;
// The elevation that puts the bullet on the line of sight at 800 m, and
// the same sight setting with the rifle canted by one degree.
const zeroed = zero(noRotation, 800);
const dialled: Shot = { ...noRotation, elevation: zeroed.elevation, windage: zeroed.windage };
const cantEffect = windageAt({ ...dialled, cant: units.fromDegrees(1) }, 800) - windageAt(dialled, 800);
console.log("\nThe windage of this shot at 800 m, with the tables as given:");
console.log(`  spin drift in still air, without earth rotation   ${(1000 * drift).toFixed(1).padStart(6)} mm`);
console.log(`  a uniform crosswind of 1 m/s adds                 ${(1000 * windEffect).toFixed(1).padStart(6)} mm`);
console.log(`    so the whole spin drift equals a crosswind of   ${(drift / windEffect).toFixed(2).padStart(6)} m/s`);
console.log(
  `  earth rotation (latitude 45 degrees, north) adds  ${(1000 * coriolis).toFixed(1).padStart(6)} mm, ${((100 * coriolis) / drift).toFixed(0)} % of the spin drift`,
);
console.log(
  `  one degree of cant, sights set for 800 m, moves it ${(1000 * Math.abs(cantEffect)).toFixed(1).padStart(5)} mm`,
);

// What the windage cannot see: a factor common to both tables. With the
// classical yaw of repose the two enter through their ratio alone. With
// the other two forms the Magnus terms, which are divided by the
// overturning moment, make a difference of second order.
const common = 1.1;
const scaled = (points: readonly (readonly [number, number])[]) =>
  // The borrowed tables are straight lines between measured nodes.
  ({ points: points.map(([mach, value]) => [mach, common * value] as const), interpolation: "linear" }) as const;
const both: SpinProperties = {
  ...spin,
  liftForce: scaled(borrowed.liftForce.points),
  overturningMoment: scaled(borrowed.overturningMoment.points),
};
console.log(`\nA factor of ${common.toFixed(2)} on both C_La and C_Ma changes the spin drift, in parts in 10^4,`);
console.log("at 100 m and at 800 m (the windage determines their ratio, not this):");
for (const [name, yawOfRepose] of [
  ["Lieske-Reiter yaw of repose", "lieskeReiter"],
  ["Bradley                    ", "bradley"],
  ["classical                  ", "classical"],
] as const) {
  const model = { kind: "modifiedPointMass", yawOfRepose } as const;
  const before: Shot = { ...withoutRotation(spin), model };
  const after: Shot = { ...withoutRotation(both), model };
  const parts = [100, 800].map((distance) => {
    const change = 1e4 * (windageAt(after, distance) / windageAt(before, distance) - 1);
    return Math.abs(change) < 0.005 ? " 0.00" : `${change < 0 ? "-" : "+"}${Math.abs(change).toFixed(2)}`;
  });
  console.log(`  ${name}  ${parts[0]}  ${parts[1]}`);
}

// What eight windages could say about the factor, before any data.
const correction: TruingSettings = { liftMomentCorrection: { kind: "liftForceScale" } };
const design = (sigma: number): Observation[] =>
  DISTANCES.map((distance) => ({ distance, kind: "windage", value: 0, uncertainty: sigma }));
const oneString: TruingConfiguration[] = [{ shot, observations: design(0.02) }];
const percent = (settings: TruingSettings, configurations: TruingConfiguration[] = oneString): string => {
  const precision = expectedTruingPrecision(configurations, settings);
  const index = precision.parameters.findIndex((p) => p.kind === "liftForceScale");
  return (100 * precision.standardErrors[index]!).toFixed(1).padStart(5);
};
console.log("\nExpected precision of one string of eight windages, 100 to 800 m, each good to 20 mm");
console.log("(computed before any observation; the standard error of the factor on C_La):");
console.log(`  crosswind exactly known, zero exactly known       ${percent(correction)} %`);
console.log(`  crosswind exactly known, zero offset fitted       ${percent({ ...correction, windageOffset: true })} %`);
console.log(
  `  crosswind known to 0.2 m/s, zero exactly known    ${percent({ ...correction, crosswindUncertainties: [0.2] })} %`,
);
console.log(
  `  crosswind known to 0.2 m/s, zero offset fitted    ${percent({ ...correction, windageOffset: true, crosswindUncertainties: [0.2] })} %`,
);
// The wind's share hardly depends on the number of ranges: one windage at
// 800 m alone, with the same wind.
const last: TruingConfiguration[] = [
  { shot, observations: [{ distance: 800, kind: "windage", value: 0, uncertainty: 0.02 }] },
];
console.log(
  `  the windage at 800 m alone, crosswind to 0.2 m/s  ${percent({ ...correction, crosswindUncertainties: [0.2] }, last)} %`,
);

// The synthetic truth: C_La 15 % above the borrowed table, the sights off
// by 0.05 mrad.
const trueFactor = 1.15;
const trueOffset = units.fromMilliradians(0.05);
const trueSpin: SpinProperties = {
  ...spin,
  liftForce: {
    points: borrowed.liftForce.points.map(([mach, value]) => [mach, trueFactor * value] as const),
    // The borrowed tables are straight lines between measured nodes.
    interpolation: "linear",
  },
};
const truth: Shot = { ...shotWith(trueSpin), windage: trueOffset };
console.log('\nSYNTHETIC truth behind the "observations" (no rifle was fired):');
console.log(
  `  C_La ${trueFactor.toFixed(2)} times the borrowed table, zero offset ${units.toMilliradians(trueOffset).toFixed(3)} mrad`,
);

// Synthetic observations of one string: the windages of the truth in a
// crosswind, each with an error of the standard deviation `sigma` (m).
const observe = (wind: number, sigma: number): Observation[] =>
  trajectory({ ...truth, wind: crosswind(wind) }, DISTANCES).map((row) => ({
    distance: row.range,
    kind: "windage",
    value: row.windage + sigma * normal(),
    uncertainty: sigma,
  }));

// One string of ordinary quality: refused.
const field = observe(0.2 * normal(), 0.02);
console.log("\nOne string, windages good to 20 mm, crosswind known to 0.2 m/s:");
try {
  const fit = fitTruing([{ shot, observations: field }], {
    ...correction,
    windageOffset: true,
    crosswindUncertainties: [0.2],
  });
  console.log(`  fitted (not expected): ${fit.estimates[0]?.value}`);
} catch (error) {
  console.log(`  refused: ${(error as Error).message}`);
}

// Nine strings in independent wind, of optimistic quality.
const strings = 9;
const sigma = 0.01;
const windSigma = 0.1;
const configurations: TruingConfiguration[] = [];
for (let i = 0; i < strings; i++) {
  const wind = windSigma * normal();
  configurations.push({ shot, observations: observe(wind, sigma) });
}
const settings: TruingSettings = {
  ...correction,
  windageOffset: true,
  crosswindUncertainties: configurations.map(() => windSigma),
};
const index = (parameters: ExpectedPrecision["parameters"], kind: string): number =>
  parameters.findIndex((p) => p.kind === kind);
console.log("\nNine strings in independent wind, windages good to 10 mm, each crosswind known to 0.1 m/s");
console.log("(optimistic). Expected precision:");
const precision = expectedTruingPrecision(configurations, settings);
console.log(
  `    factor on C_La       ${(100 * precision.standardErrors[index(precision.parameters, "liftForceScale")]!).toFixed(1)} % of itself`,
);
console.log(
  `    windage zero offset  ${units.toMilliradians(precision.standardErrors[index(precision.parameters, "windageOffset")]!).toFixed(3)} mrad`,
);
const fit = fitTruing(configurations, settings);
console.log(`  The fit (${100 * fit.confidenceLevel} % intervals):`);
const k = fit.estimates[index(fit.parameters, "liftForceScale")]!;
console.log(
  `    factor on C_La       ${k.value.toFixed(3)} +/- ${k.standardError.toFixed(3)}  [${k.lower.toFixed(3)}, ${k.upper.toFixed(3)}]`,
);
const offset = fit.estimates[index(fit.parameters, "windageOffset")]!;
const mrad = (angle: number): string => units.toMilliradians(angle).toFixed(3);
console.log(
  `    windage zero offset  ${mrad(offset.value)} +/- ${mrad(offset.standardError)} mrad  [${mrad(offset.lower)}, ${mrad(offset.upper)}]`,
);
console.log(`    chi-squared ${fit.chiSquared.toFixed(1)} with ${fit.degreesOfFreedom} degrees of freedom`);
console.log("  The factor is one on the ratio C_La / C_Ma. That it is the lift force table which");
console.log("  was in error is this example's choice of a carrier, not a finding of the fit.");

// The corrected projectile.
const corrected = shotWith(correctedSpinProperties(spin, fit));
console.log("  the corrected tables:");
printOrigins(coefficientOrigins(corrected));

// The band of the windage at 800 m, before and after. THIS EXAMPLE'S OWN
// ASSUMPTIONS for how well the borrowed tables fit this bullet: 10 % of
// C_La and 5 % of C_Ma, each whole curve together.
const liftSimilarity = 0.1;
const momentSimilarity = 0.05;
const nodeScatter = borrowedNodeScatterUncertainties(
  id,
  own,
  referenceRepeatShotScatter(id, "liftForce").standardDeviation,
  referenceRepeatShotScatter(id, "overturningMoment").standardDeviation,
);
const relative = (profile: number) => ({ scale: "relative", profile }) as const;
const before: CoefficientTerm[] = [
  ...nodeScatter,
  { members: [{ coefficient: "liftForce", uncertainty: relative(liftSimilarity) }] },
  { members: [{ coefficient: "overturningMoment", uncertainty: relative(momentSimilarity) }] },
];
// After the fit, the uncertainty of the ratio is the fit's, on the
// carrier. An error common to both tables does not move the drift and was
// not determined: it stays, as one term shared by the two.
const after: CoefficientTerm[] = [
  ...nodeScatter,
  {
    members: [
      { coefficient: "liftForce", uncertainty: relative(momentSimilarity) },
      { coefficient: "overturningMoment", uncertainty: relative(momentSimilarity) },
    ],
  },
  ...truedCoefficientUncertainties(fit),
];
const band = (of: Shot, terms: readonly CoefficientTerm[]): string =>
  monteCarlo(
    {
      shot: of,
      target: { distance: 800, shape: { kind: "circle", radius: 5 } },
      inputs: {},
      coefficientUncertainties: terms,
      failedSamples: "count",
    },
    2000,
    2024,
    [0.05, 0.5, 0.95],
  )
    .percentiles.map((p) => (1000 * p.windage).toFixed(0))
    .join(", ");
console.log("\nWindage at 800 m in still air (spin drift and earth rotation), 5 %, 50 %, 95 % of 2000");
console.log("samples, with the scatter of the reference's nodes and:");
console.log(`  before, this example's assumed 10 % of C_La and 5 % of C_Ma:  ${band(shot, before)} mm`);
console.log(`  after, the fit's uncertainty of the factor:                   ${band(corrected, after)} mm`);
console.log(`  (the synthetic truth: ${(1000 * windageAt({ ...truth, windage: 0 }, 800)).toFixed(0)} mm)`);
console.log("The band after the fit is conditional on the twist, the moments of inertia, the spin");
console.log("damping, the Magnus coefficients, the cant and the drag being exact: their errors are");
console.log("inside the fitted factor. Nothing is extended beyond the Mach range of the tables.");
console.log("\nThe coefficients are another projectile's, corrected by one fitted number. Results are");
console.log("approximate simulations; verify before any real-world use.");
