// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The spin drift of a bullet as a band, not a single number: a Monte Carlo
// analysis and an error budget with uncertain aerodynamic coefficient
// tables.
//
// The bullet is the 168 Grain Sierra International of R. L. McCoy, "The
// Aerodynamic Characteristics of 7.62mm Match Bullets", BRL Memorandum
// Report BRL-MR-3733 (1988), with the modified point-mass model and the
// Lieske–Reiter yaw of repose. Where each input comes from:
//
// - mass properties, overturning moment and lift force coefficients: the
//   report's measurements. Their uncertainty here is the scatter of the
//   measured nodes, from the pooled scatter of the repeat shots, which
//   rests on very few rounds: the program prints its degrees of freedom.
// - spin damping, Magnus force and Magnus moment coefficients: SPIN-73
//   estimates (R. H. Whyte, Picatinny Arsenal Technical Report 4588, 1973)
//   for an ILLUSTRATIVE geometry, not the measured shape of this bullet.
//   The uncertainty of the Magnus moment is the SPIN-73 report's probable
//   error, a statistic of that report's fit to its data (59 to 72 data
//   points, by its Table 1); the report's sample cases are projectiles
//   of 20 mm to 175 mm, much larger than a rifle bullet. The normal
//   distribution is this library's assumption.
// - the uncertainties of the spin damping and Magnus force coefficients
//   are THIS EXAMPLE'S OWN ASSUMPTIONS: no source gives a figure.
// - the drag is the G7 function with a form factor of 1, an illustrative
//   choice and not a measurement of this bullet. It is not varied here.
//
// The band is the spread of the model's output under these stated
// uncertainties. It contains no error of the model itself.
//
// Run with `node spin-drift-band.ts` (Node 22.18 or later).

import {
  type CoefficientTerm,
  type Spin73Coefficient,
  type Spin73Geometry,
  type UncertaintyAnalysis,
  errorBudget,
  init,
  monteCarlo,
  nominalImpact,
  referenceNodeScatterUncertainty,
  referenceRepeatShotScatter,
  referenceSpinProperties,
  spin73CoefficientTable,
  spin73MagnusMomentUncertainty,
  units,
} from "openballistics";

await init();

const id = "sierra168International";

// Measured: mass properties and the tables of C_Ma and C_La, for a 12 inch
// twist.
const measured = referenceSpinProperties(id, { length: units.fromInches(12), direction: "right" });

// Estimated: C_lp, C_Npa and C_Mpa by SPIN-73 for an illustrative 7.62 mm
// boattailed geometry, over the Mach numbers 0.8 to 2.5 where the report
// states a probable error of the Magnus moment.
const geometry: Spin73Geometry = {
  referenceDiameter: measured.diameter,
  totalLength: 4.2,
  noseLength: 2.3,
  centerOfGravity: 2.6,
  boattailLength: 0.6,
};
const table = (coefficient: Spin73Coefficient) =>
  spin73CoefficientTable(geometry, coefficient, { machRange: [0.8, 2.5], interpolation: "linear" });

// The scatter of repeat shots about the means of their nodes.
const momentScatter = referenceRepeatShotScatter(id, "overturningMoment");
const liftScatter = referenceRepeatShotScatter(id, "liftForce");
console.log("Pooled scatter of repeat shots (one round, one standard deviation):");
console.log(`  C_Ma ${momentScatter.standardDeviation.toFixed(3)} with ${momentScatter.degreesOfFreedom} degrees of freedom`);
console.log(`  C_La ${liftScatter.standardDeviation.toFixed(3)} with ${liftScatter.degreesOfFreedom} degrees of freedom`);
console.log("  (with so few degrees of freedom the true scatter is poorly known)");

// This example's own assumptions, where no source gives a figure.
const spinDampingRelative = 0.1;
const magnusForceRelative = 0.25;
console.log("\nAssumed by this example, not taken from any source:");
console.log(`  C_lp   ${(100 * spinDampingRelative).toFixed(0)} % (one standard deviation, the whole curve together)`);
console.log(`  C_Npa  ${(100 * magnusForceRelative).toFixed(0)} % (one standard deviation, the whole curve together)`);

const names = [
  "C_Ma node scatter (measured nodes)",
  "C_La node scatter (measured nodes)",
  "C_Mpa SPIN-73 probable error",
  "C_lp (this example's assumption)",
  "C_Npa (this example's assumption)",
];

const cases = [
  ["fully correlated across Mach number", "full"],
  ["independent at each Mach number of the report", "independent"],
] as const;

for (const [label, acrossMach] of cases) {
  const terms: CoefficientTerm[] = [
    {
      members: [
        {
          coefficient: "overturningMoment",
          uncertainty: referenceNodeScatterUncertainty(id, "overturningMoment", momentScatter.standardDeviation),
        },
      ],
    },
    {
      members: [
        {
          coefficient: "liftForce",
          uncertainty: referenceNodeScatterUncertainty(id, "liftForce", liftScatter.standardDeviation),
        },
      ],
    },
    { members: [{ coefficient: "magnusMoment", uncertainty: spin73MagnusMomentUncertainty(acrossMach) }] },
    { members: [{ coefficient: "spinDamping", uncertainty: { scale: "relative", profile: spinDampingRelative } }] },
    { members: [{ coefficient: "magnusForce", uncertainty: { scale: "relative", profile: magnusForceRelative } }] },
  ];
  const analysis: UncertaintyAnalysis = {
    shot: {
      projectile: {
        // Illustrative: G7 drag with a form factor of 1.
        drag: { kind: "g7" },
        mass: measured.mass,
        diameter: measured.diameter,
        formFactor: 1,
        spin: {
          ...measured,
          spinDamping: table("spinDamping"),
          magnusForce: table("magnusForce"),
          magnusMoment: table("magnusMoment"),
        },
      },
      atmosphere: { kind: "standard" },
      // Mach 2.06 at the muzzle and above Mach 0.8 at the target: inside
      // every table. A table is never extrapolated.
      muzzleVelocity: units.fromFeetPerSecond(2300),
      model: { kind: "modifiedPointMass", yawOfRepose: "lieskeReiter" },
    },
    target: { distance: 500, shape: { kind: "circle", radius: 5 } },
    coefficientUncertainties: terms,
    failedSamples: "count",
  };

  console.log(`\nMagnus moment error ${label}`);
  const cm = (meters: number): string => (100 * meters).toFixed(2);
  console.log(`  spin drift at 500 m with the tables as given: ${cm(nominalImpact(analysis).windage)} cm`);
  const result = monteCarlo(analysis, 2000, 2024, [0.05, 0.5, 0.95]);
  const quantiles = result.percentiles.map((p) => cm(p.windage)).join(", ");
  console.log(`  5 %, 50 %, 95 % of ${result.samples} samples: ${quantiles} cm`);
  // The modified point-mass model rejects a sample whose gyroscopic
  // stability factor is 1 or less, so such samples are among the rejected
  // ones and the gyroscopic count of the flags is zero by construction: it
  // is not printed. No pitch damping table is given here, so the dynamic
  // criterion cannot be formed: it is reported as not evaluated, which is
  // not the same as none flagged.
  const count = (flagged: number | undefined): string => (flagged === undefined ? "not evaluated" : String(flagged));
  console.log(`  samples the model rejected, gyroscopically unstable ones included: ${result.failures.length}`);
  console.log(
    `  dynamic stability criterion of the linear theory, samples flagged: ${count(result.dynamicallyUnstableSamples)}`,
  );
  const budget = errorBudget(analysis);
  console.log("  share of the linearised variance of the drift:");
  // Largest share of the drift first (the budget itself is ordered by
  // height and windage together).
  const rows = [...budget.contributions].sort((a, b) => b.windageVariance - a.windageVariance);
  for (const row of rows) {
    if (row.term === undefined) continue;
    const share = (100 * row.windageVariance) / budget.windageVariance;
    console.log(`    ${share.toFixed(1).padStart(5)} %  ${names[row.term] ?? ""}`);
  }
}
console.log("\nResults are approximate simulations; verify before any real-world use.");
