// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Estimates the gyroscopic stability factor at the muzzle, and the twist
// for a chosen stability factor, with Don Miller's empirical twist rule
// (D. Miller, "A New Rule for Estimating Rifling Twist", Precision
// Shooting, March 2005; "How Good Are Simple Rules For Estimating Rifling
// Twist", Precision Shooting, June 2009) and its form for plastic-tipped
// bullets (M. W. Courtney and D. G. Miller, "A Stability Formula for
// Plastic-Tipped Bullets", arXiv:1410.5340, arXiv:1410.5737).
//
// The rule is an empirical fit, not a physical model. Its author's test
// gives the twist with a standard deviation of 2.8 % over 40 measured
// cases (about double on the stability factor), for bullets 3.14 to 5.48
// calibres long at 1120 to 3696 ft/s; outside those cases the estimate is
// still given, with a flag, as the last part of this example shows. It
// gives the value at the muzzle only. Where the overturning moment
// coefficient of a projectile is known, the stability factor that a
// trajectory reports is the physical result and the one to use.
//
// The first bullet has the mass, diameter and length that the 2005
// article gives for its first worked case (168 gr, 0.308 in, 3.98
// calibres) and the second the lengths that Courtney and Miller give for
// a 53 gr bullet (0.829 in, of which 0.688 in metal; its diameter is
// taken as 0.224 in). The third is made up. The twists, velocities and
// air densities are illustrative.
//
// Run with `node miller-stability.ts` (Node 22.18 or later).

import {
  type MillerEstimate,
  type MillerStability,
  init,
  millerStabilityFactor,
  millerTwistFor,
  units,
} from "openballistics";

await init();

function flags(estimate: MillerEstimate): string {
  const notes: string[] = [];
  if (estimate.plasticTipForm) notes.push("plastic-tip form");
  if (estimate.lengthOutsideTestedRange) notes.push("length outside the tested cases");
  if (estimate.velocityOutsideTestedRange) notes.push("velocity outside the tested cases");
  return notes.length === 0 ? "" : `  [${notes.join("; ")}]`;
}

function show(label: string, rule: MillerStability): void {
  const estimate = millerStabilityFactor(rule);
  console.log(`${label.padEnd(52)} ${estimate.value.toFixed(2).padStart(5)}${flags(estimate)}`);
}

const twist = { length: units.fromInches(12), direction: "right" } as const;

console.log("Estimated stability factor at the muzzle (Miller's rule)");
console.log();
console.log("168 gr, 0.308 in, 3.98 calibres, 12 in twist");
const d = 0.308;
const matchBullet: MillerStability = {
  mass: units.fromGrains(168),
  diameter: units.fromInches(d),
  length: units.fromInches(3.98 * d),
  twist,
};
show("  reference conditions (2800 ft/s, 0.075126 lb/ft3)", matchBullet);
const slower: MillerStability = { ...matchBullet, muzzleVelocity: units.fromFeetPerSecond(2600) };
show("  2600 ft/s", slower);
// Cold, dense air lowers the stability factor in proportion.
show("  2600 ft/s, air of 1.40 kg/m3", { ...slower, airDensity: 1.4 });
// Thin air at altitude raises it.
show("  2600 ft/s, air of 0.95 kg/m3", { ...slower, airDensity: 0.95 });

console.log();
console.log("  twist estimated for a stability factor, at 2600 ft/s:");
for (const wanted of [1.3, 1.5, 2.0]) {
  const estimate = millerTwistFor(slower, wanted);
  const inches = units.toInches(estimate.twist.length).toFixed(2).padStart(5);
  console.log(`    ${wanted.toFixed(1)}: one turn in ${inches} in`);
}

console.log();
console.log("53 gr, 0.224 in, 0.829 in long with a plastic tip, 12 in twist, 3200 ft/s");
const tippedAsSolid: MillerStability = {
  mass: units.fromGrains(53),
  diameter: units.fromInches(0.224),
  length: units.fromInches(0.829),
  twist,
  muzzleVelocity: units.fromFeetPerSecond(3200),
};
show("  original form (tip counted as metal)", tippedAsSolid);
show("  metal length 0.688 in", { ...tippedAsSolid, metalLength: units.fromInches(0.688) });

console.log();
console.log("A made-up 180 gr, 0.264 in bullet 6 calibres long, 7 in twist, 2900 ft/s");
const long: MillerStability = {
  mass: units.fromGrains(180),
  diameter: units.fromInches(0.264),
  length: units.fromInches(6.0 * 0.264),
  twist: { length: units.fromInches(7), direction: "right" },
  muzzleVelocity: units.fromFeetPerSecond(2900),
};
show("  longer than any bullet of the rule's test", long);
show("  at 1050 ft/s (the value for 1120 ft/s is used)", { ...long, muzzleVelocity: units.fromFeetPerSecond(1050) });

console.log();
console.log("These are estimates of an empirical rule. Verify before any real-world use.");
