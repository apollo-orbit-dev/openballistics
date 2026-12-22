// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Borrowing the measured lift force and overturning moment coefficients
// of a reference projectile for a bullet that has none of its own, and
// what the result says about where its numbers came from.
//
// This is a named approximation. The borrowed coefficients are those of
// another projectile; that the two are similar enough is the caller's
// claim, which nothing here verifies.
//
// EVERY INPUT DESCRIBING THE BULLET BELOW IS ILLUSTRATIVE. It is a
// made-up .308 inch boattailed match bullet, not a measurement of any
// real one:
//
// - its dimensions, centre of gravity, mass and moments of inertia;
// - its drag: the G7 function with a form factor of 1;
// - the twist, the muzzle velocity and the distance.
//
// Where the coefficients come from:
//
// - overturning moment and lift force: borrowed from the 168 Grain Sierra
//   International of R. L. McCoy, "The Aerodynamic Characteristics of
//   7.62mm Match Bullets", BRL Memorandum Report BRL-MR-3733 (1988), the
//   overturning moment transferred to this bullet's centre of gravity.
//   The reference is chosen by this example after printing the
//   differences from each 7.62 mm reference: the library does not choose.
// - spin damping, Magnus force and Magnus moment: SPIN-73 estimates
//   (R. H. Whyte, Picatinny Arsenal Technical Report 4588, 1973) for the
//   bullet's own illustrative geometry.
//
// The uncertainties: the scatter of the reference's nodes is the pooled
// scatter of its repeat shots; the SPIN-73 probable error of the Magnus
// moment is that report's. THE OTHERS ARE THIS EXAMPLE'S OWN ASSUMPTIONS,
// printed as such: the uncertainty of the centre of gravity, the
// allowance for the difference of the two shapes (the library has no
// default for it and no number that would justify one), and those of the
// spin damping and Magnus force.
//
// The band is the spread of the model's output under these stated
// uncertainties. It contains no error of the model itself.
//
// Run with `node borrowed-coefficients.ts` (Node 22.18 or later).

import {
  type BorrowWarning,
  type CoefficientOrigins,
  type CoefficientTable,
  type CoefficientTerm,
  type OwnProjectile,
  type ReferenceProjectileId,
  type Shot,
  type Spin73Coefficient,
  type Spin73Geometry,
  type UncertaintyAnalysis,
  airAt,
  borrowCoefficients,
  borrowedNodeScatterUncertainties,
  boattailAngle,
  errorBudget,
  init,
  monteCarlo,
  nominalImpact,
  referenceData,
  referenceRepeatShotScatter,
  referenceSpinProperties,
  shiftUncertainty,
  spin73CoefficientTable,
  spin73MagnusMomentUncertainty,
  trajectory,
  units,
} from "openballistics";

await init();

const signed = (value: number | null, digits: number): string =>
  value === null ? "n/a" : (value >= 0 ? "+" : "") + value.toFixed(digits);

function printOrigins(origins: CoefficientOrigins): void {
  console.log(`    borrowed:  ${origins.borrowed.join(", ") || "none"}`);
  console.log(`    estimated: ${origins.estimated.join(", ") || "none"}`);
}

function describe(warning: BorrowWarning): string {
  const span = (what: string, unit: string, difference: number, studySpan: number, digits: number): string =>
    `${what} differs by ${signed(difference, digits)} ${unit}; the comparison spans ${studySpan.toFixed(digits)}`;
  switch (warning.kind) {
    case "totalLengthDifferenceOutsideStudy":
      return span("total length", "calibres", warning.difference, warning.studySpan, 2);
    case "noseLengthDifferenceOutsideStudy":
      return span("nose length", "calibres", warning.difference, warning.studySpan, 2);
    case "boattailLengthDifferenceOutsideStudy":
      return span("boattail length", "calibres", warning.difference, warning.studySpan, 2);
    case "boattailAngleDifferenceOutsideStudy":
      return span("boattail angle", "degrees", units.toDegrees(warning.difference), units.toDegrees(warning.studySpan), 1);
    case "meplatDifferenceOutsideStudy":
      return span("meplat diameter", "calibres", warning.difference, warning.studySpan, 2);
    case "ogiveRadiusDifferenceOutsideStudy":
      return span("ogive radius", "calibres", warning.difference, warning.studySpan, 2);
    case "centerOfGravityShiftOutsideStudy":
      return `centre of gravity shifted by ${signed(warning.shift, 2)} calibres; the comparison spans ${warning.studySpan.toFixed(2)}`;
    case "differentDiameter":
      return `diameter is ${warning.ratio.toFixed(3)} times the reference's; no correction is made`;
    case "boattailShapeNotComparable":
      return "the boattail angles cannot be compared";
    case "referenceNodesNotReducedToZeroYaw":
      return "the reference's nodes are range values at yaw, not reduced to zero yaw";
    case "singleRoundNodes":
      return `${warning.count} of the ${warning.coefficient} nodes are single rounds`;
    case "largestNodeGap":
      return `${warning.coefficient}: a straight line spans Mach ${warning.from.toFixed(3)} to ${warning.to.toFixed(3)} between measured nodes`;
    default:
      return JSON.stringify(warning);
  }
}

/** Straight lines between the points of a table (the tables used here are linear). */
function at(table: CoefficientTable, mach: number): number {
  const points = table.points;
  for (let i = 1; i < points.length; i++) {
    const [m0, c0] = points[i - 1]!;
    const [m1, c1] = points[i]!;
    if (mach >= m0 && mach <= m1) return c0 + ((c1 - c0) * (mach - m0)) / (m1 - m0);
  }
  throw new Error(`Mach ${mach} is outside the table`);
}

// ILLUSTRATIVE bullet: .308 inch, 4.00 calibres long, a 2.25 calibre
// secant ogive nose (headshape R_T/R 0.95) with a 0.22 calibre meplat, a
// 0.55 calibre boattail to a base of 0.78 calibre, and the centre of
// gravity 1.60 calibres from the base.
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
const geometry = own.geometry;
const centerOfGravityFromNose = geometry.totalLength - own.centerOfGravityFromBase / diameter;

// The differences from each 7.62 mm reference, as data. Nothing is
// refused and nothing is ranked: the caller looks and chooses.
const candidates: readonly ReferenceProjectileId[] = ["m118Match", "sierra190Matchking", "sierra168International"];
const first = borrowCoefficients("sierra168International", own);
console.log("Illustrative .308 inch bullet (not a real one):");
console.log(
  `  total ${geometry.totalLength.toFixed(2)}, nose ${geometry.noseLength.toFixed(2)}, ogive radius ${(first.ownOgiveRadiusCalibers ?? Number.NaN).toFixed(2)}, meplat ${(geometry.meplatDiameter ?? 0).toFixed(2)}, boattail ${(geometry.boattailLength ?? 0).toFixed(2)} calibres at ${units.toDegrees(boattailAngle(geometry) ?? Number.NaN).toFixed(1)} degrees`,
);
console.log(`  centre of gravity ${centerOfGravityFromNose.toFixed(2)} calibres from the nose tip`);
console.log("\nDifferences, this bullet minus the reference (calibres; angle in degrees):");
console.log(
  `  ${"reference".padEnd(32)} ${["total", "nose", "ogive", "meplat", "bt", "angle", "cg"].map((s) => s.padStart(6)).join(" ")}  outside the comparison`,
);
for (const candidate of candidates) {
  const borrowed = borrowCoefficients(candidate, own);
  const d = borrowed.differences;
  const columns = [
    signed(d.totalLengthCalibers, 2),
    signed(d.noseLengthCalibers, 2),
    signed(d.ogiveRadiusCalibers, 2),
    signed(d.meplatDiameterCalibers, 2),
    signed(d.boattailLengthCalibers, 2),
    signed(d.boattailAngle === null ? null : units.toDegrees(d.boattailAngle), 1),
    signed(d.centerOfGravityShift, 2),
  ];
  console.log(
    `  ${borrowed.referenceName.padEnd(32)} ${columns.map((s) => s.padStart(6)).join(" ")}  ${borrowed.withinStudySpan ? "no" : "yes"}`,
  );
}

// This example's choice: the 168 Grain Sierra International, the closest
// in total length and nose length.
const id: ReferenceProjectileId = "sierra168International";
const borrowed = borrowCoefficients(id, own);
const source = referenceData(id).source;
console.log(`\nBorrowing from: ${borrowed.referenceName}`);
console.log(`  ${source.citation}`);
console.log(
  `  shift of the centre of gravity: ${signed(borrowed.shift, 3)} calibres (positive toward the tail)`,
);
const [low, high] = borrowed.machRange;
const sound = airAt({ kind: "standard" }, 0).speedOfSound;
console.log(
  `  the borrowed tables exist from Mach ${low.toFixed(3)} to ${high.toFixed(4)} (${Math.ceil(low * sound)} to ${Math.floor(high * sound)} m/s at sea level, 15 degrees C); nothing outside`,
);
console.log("  what the library says about them:");
for (const warning of borrowed.warnings) console.log(`    - ${describe(warning)}`);
console.log(
  `  every difference inside the spans of the comparison: ${borrowed.withinStudySpan} (says nothing about accuracy)`,
);

// ILLUSTRATIVE twist; the reference's own tables for comparison.
const twist = { length: units.fromInches(12), direction: "right" } as const;
const measured = referenceSpinProperties(id, twist);
console.log("  Mach     C_Ma reference  C_Ma transferred  C_La");
for (const mach of [0.8, 1.2, 1.6, 2.0, 2.2]) {
  console.log(
    `  ${mach.toFixed(1)}      ${at(measured.overturningMoment, mach).toFixed(3)}           ${at(borrowed.overturningMoment, mach).toFixed(3)}             ${at(borrowed.liftForce, mach).toFixed(3)}`,
  );
}

// Estimated for this bullet's own geometry by SPIN-73, over the Mach
// numbers 0.8 to 2.5 where the report states a probable error of the
// Magnus moment.
const spin73: Spin73Geometry = {
  referenceDiameter: diameter,
  totalLength: geometry.totalLength,
  noseLength: geometry.noseLength,
  centerOfGravity: centerOfGravityFromNose,
  boattailLength: 0.55,
  meplatDiameter: 0.22,
};
const table = (coefficient: Spin73Coefficient) =>
  spin73CoefficientTable(spin73, coefficient, { machRange: [0.8, 2.5], interpolation: "linear" });

// ILLUSTRATIVE mass properties (175 grains; moments of inertia of the
// order of those measured for 7.62 mm match bullets), drag (G7 with a
// form factor of 1) and muzzle velocity, chosen inside the borrowed
// tables: 2300 ft/s is Mach 2.06 at sea level, below the top of the
// borrowed range (Mach 2.2105), and the bullet is still above Mach 0.8 at
// the target. A faster load would leave the tables, and the model would
// throw an error instead of extrapolating.
const mass = units.fromGrains(175);
const muzzleVelocity = units.fromFeetPerSecond(2300);
const shot: Shot = {
  projectile: {
    drag: { kind: "g7" },
    mass,
    diameter,
    formFactor: 1,
    spin: {
      mass,
      diameter,
      axialMomentOfInertia: 0.72e-7,
      transverseMomentOfInertia: 7.2e-7,
      twist,
      // The borrowed tables carry their origin.
      liftForce: borrowed.liftForce,
      overturningMoment: borrowed.overturningMoment,
      spinDamping: table("spinDamping"),
      magnusForce: table("magnusForce"),
      magnusMoment: table("magnusMoment"),
    },
  },
  atmosphere: { kind: "standard" },
  muzzleVelocity,
  model: { kind: "modifiedPointMass", yawOfRepose: "lieskeReiter" },
};
console.log(
  `\nMuzzle velocity ${muzzleVelocity.toFixed(0)} m/s, Mach ${(muzzleVelocity / sound).toFixed(2)}: inside the borrowed range.`,
);

// Every trajectory point says which coefficients were not the caller's
// own measurements.
const distance = 500;
console.log("\nTrajectory (modified point-mass model):");
for (const row of trajectory(shot, [250, distance])) {
  console.log(
    `  ${row.range.toFixed(0).padStart(4)} m: Mach ${row.mach.toFixed(2)}, spin drift ${(100 * row.windage).toFixed(2)} cm`,
  );
  printOrigins(row.coefficientOrigins);
}

// The scatter of the reference's repeat shots.
const momentScatter = referenceRepeatShotScatter(id, "overturningMoment");
const liftScatter = referenceRepeatShotScatter(id, "liftForce");
console.log("\nPooled scatter of the reference's repeat shots (one round, one standard deviation):");
console.log(`  C_Ma ${momentScatter.standardDeviation.toFixed(3)} with ${momentScatter.degreesOfFreedom} degrees of freedom`);
console.log(`  C_La ${liftScatter.standardDeviation.toFixed(3)} with ${liftScatter.degreesOfFreedom} degrees of freedom`);

// This example's own assumptions.
const shiftStandardDeviation = 0.03;
const momentSimilarity = 0.05;
const liftSimilarity = 0.1;
const spinDampingRelative = 0.1;
const magnusForceRelative = 0.25;
console.log("\nAssumed by this example, not taken from any source (one standard deviation):");
console.log(`  shift of the centre of gravity  ${shiftStandardDeviation.toFixed(2)} calibre`);
console.log(
  `  difference of the two shapes    ${(100 * momentSimilarity).toFixed(0)} % of C_Ma and ${(100 * liftSimilarity).toFixed(0)} % of C_La, each whole curve together`,
);
console.log(
  `  C_lp ${(100 * spinDampingRelative).toFixed(0)} %, C_Npa ${(100 * magnusForceRelative).toFixed(0)} %, each whole curve together`,
);

// The terms, in order: the scatter of the C_Ma nodes; one term for each
// C_La node of the reference (which also moves the transferred C_Ma);
// then the terms added here.
const scatterTerms = borrowedNodeScatterUncertainties(
  id,
  own,
  liftScatter.standardDeviation,
  momentScatter.standardDeviation,
);
const liftNodes = scatterTerms.length - 1;
const terms: CoefficientTerm[] = [
  ...scatterTerms,
  {
    members: [
      {
        coefficient: "overturningMoment",
        // The normal force of the transfer times the uncertainty of the shift.
        uncertainty: shiftUncertainty(borrowed.normalForce, shiftStandardDeviation),
      },
    ],
  },
  { members: [{ coefficient: "overturningMoment", uncertainty: { scale: "relative", profile: momentSimilarity } }] },
  { members: [{ coefficient: "liftForce", uncertainty: { scale: "relative", profile: liftSimilarity } }] },
  { members: [{ coefficient: "magnusMoment", uncertainty: spin73MagnusMomentUncertainty("full") }] },
  { members: [{ coefficient: "spinDamping", uncertainty: { scale: "relative", profile: spinDampingRelative } }] },
  { members: [{ coefficient: "magnusForce", uncertainty: { scale: "relative", profile: magnusForceRelative } }] },
];
const labels = [
  "C_Ma node scatter of the reference",
  "C_La node scatter of the reference (with its part in C_Ma)",
  "shift of the centre of gravity (this example's assumption)",
  "C_Ma difference of the shapes (this example's assumption)",
  "C_La difference of the shapes (this example's assumption)",
  "C_Mpa SPIN-73 probable error",
  "C_lp (this example's assumption)",
  "C_Npa (this example's assumption)",
];
// The group of a term: 0, then 1 for every lift force node, then one each.
const group = (term: number): number => (term === 0 ? 0 : term <= liftNodes ? 1 : term - liftNodes + 1);

const analysis: UncertaintyAnalysis = {
  shot,
  target: { distance, shape: { kind: "circle", radius: 5 } },
  inputs: {},
  coefficientUncertainties: terms,
  failedSamples: "count",
};
console.log(
  `\nSpin drift at ${distance} m with the tables as given: ${(100 * nominalImpact(analysis).windage).toFixed(2)} cm`,
);
const result = monteCarlo(analysis, 2000, 2024, [0.05, 0.5, 0.95]);
const [p5, p50, p95] = result.percentiles.map((p) => (100 * p.windage).toFixed(2));
console.log(`  5 %, 50 %, 95 % of ${result.samples} samples: ${p5}, ${p50}, ${p95} cm`);
console.log(`  samples the model rejected: ${result.failures.length}`);
console.log("  the Monte Carlo result carries the same record:");
printOrigins(result.coefficientOrigins);

const budget = errorBudget(analysis);
console.log("  share of the linearised variance of the drift:");
const shares = labels.map(() => 0);
for (const row of budget.contributions) {
  if (row.input === "coefficientTerm" && row.term !== undefined) {
    const index = group(row.term);
    if (index < shares.length) shares[index]! += row.windageVariance / budget.windageVariance;
  }
}
const rows = shares.map((share, i) => [share, labels[i]!] as const).sort((a, b) => b[0] - a[0]);
for (const [share, label] of rows) console.log(`    ${(100 * share).toFixed(1).padStart(5)} %  ${label}`);
console.log("  the error budget carries the same record:");
printOrigins(budget.coefficientOrigins);

console.log("\nThe borrowed coefficients are another projectile's. This is a named approximation,");
console.log("not a measurement of this bullet. Results are approximate simulations; verify before");
console.log("any real-world use.");
