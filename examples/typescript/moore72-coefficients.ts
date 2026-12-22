// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Lift force and overturning moment coefficients of a bullet below Mach
// 1.2, estimated from its shape with the empirical normal-force routine of
// F. G. Moore, "Body Alone Aerodynamics of Guided and Unguided Projectiles
// at Subsonic, Transonic and Supersonic Mach Numbers", NWL Technical
// Report TR-2796 (1972), combined with SPIN-73 estimates of the
// spin-dependent coefficients, and what a spin-dependent trajectory model
// would still lack.
//
// The method is an empirical fit to artillery shells, not a physical
// model. For small-arms bullets it is a rough estimate: against
// spark-range measurements of six bullets it was within about 10 to 15 %
// below Mach 1.05, and from Mach 1.05 to 1.16 the lift was about 19 % low
// and the overturning moment about 23 % high on average. Use measured
// coefficients where they exist.
//
// The shape is that of a 7.62 mm match bullet of 4.19 calibres with a
// 9.5 degree boattail. The mass, the moments of inertia, the ballistic
// coefficient, the twist and the muzzle velocity are illustrative choices
// of this example, not measurements of a bullet or a load.
//
// Run with `node moore72-coefficients.ts` (Node 22.18 or later).

import {
  type Moore72Geometry,
  type Projectile,
  type Shot,
  type Spin73Geometry,
  dragCoefficient,
  estimateMoore72,
  init,
  moore72CoefficientTable,
  moore72CoefficientsAt,
  spin73CoefficientTable,
  trajectory,
  units,
} from "openballistics";

await init();

// The profile, with one calibre of 7.82 mm: a secant ogive of 7 calibres
// radius from a 0.18-calibre meplat to the cylinder at 2.16 calibres, the
// cylinder to 3.45, and a boattail to a 0.752-calibre base at 4.19. The
// centre of gravity is 2.39 calibres aft of the meplat.
const d = 0.00782;
const geometry: Moore72Geometry = {
  kind: "profile",
  profile: {
    start: { x: 0, radius: 0.09 * d },
    segments: [
      { kind: "arc", x: 2.16 * d, radius: 0.5 * d, arcRadius: 7 * d, curvature: "convex" },
      { kind: "line", x: 3.45 * d, radius: 0.5 * d },
      { kind: "line", x: 4.19 * d, radius: 0.3762 * d },
    ],
  },
  centerOfGravity: 2.39 * d,
};

const estimate = estimateMoore72(geometry);
const body = estimate.geometry;
console.log("Body as the estimator reads it (calibres):");
console.log(
  `  nose ${body.noseLength.toFixed(2)}, afterbody ${body.afterbodyLength.toFixed(2)}, ` +
    `boattail ${body.boattailLength.toFixed(2)}; nose volume ${body.noseVolume.toFixed(4)}`,
);
console.log(
  `  base diameter ${body.baseDiameter.toFixed(3)}, used as ${body.effectiveBaseDiameter.toFixed(3)}`,
);
for (const warning of estimate.warnings) {
  if (warning.kind === "boattailAngleLimited") {
    console.log("warning: the boattail is steeper than the method credits; it is computed as five degrees");
  } else if (warning.kind === "aboveSampleMachSpan") {
    console.log(
      `warning: from Mach ${warning.above} to ${warning.to} no printed result of the report checks the estimate`,
    );
  } else {
    console.log(`warning: ${warning.kind}`);
  }
}

console.log("\n  Mach    C_Na   x_cp (cal)   C_Ma (c.g.)");
for (const mach of [0, 0.5, 0.7, 0.8, 0.9, 0.95, 1, 1.05, 1.1, 1.18]) {
  const node = moore72CoefficientsAt(geometry, mach);
  console.log(
    `${mach.toFixed(2).padStart(6)}  ${node.normalForceSlope.toFixed(3).padStart(6)}  ` +
      `${node.centerOfPressure.toFixed(3).padStart(10)}  ${node.overturningMomentSlope.toFixed(3).padStart(12)}`,
  );
}

// SPIN-73 for the spin damping and Magnus force of the same proportions.
const proportions: Spin73Geometry = {
  referenceDiameter: d,
  totalLength: 4.19,
  noseLength: 2.16,
  centerOfGravity: 2.39,
  boattailLength: 0.74,
  meplatDiameter: 0.18,
};
const spinDamping = spin73CoefficientTable(proportions, "spinDamping", { interpolation: "linear" });
const magnusForce = spin73CoefficientTable(proportions, "magnusForce", { interpolation: "linear" });

// The projectile as its trajectory is computed: the G7 drag function with
// a ballistic coefficient of 0.22 lb/in², and spin properties with the
// mass, the diameter, the moments of inertia and an 8 inch twist. All
// illustrative choices.
const projectile: Projectile = {
  drag: { kind: "g7" },
  ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.22) },
  spin: {
    mass: 0.0113,
    diameter: d,
    axialMomentOfInertia: 7.2e-8,
    transverseMomentOfInertia: 7.4e-7,
    twist: { length: units.fromInches(8), direction: "right" },
    spinDamping,
    magnusForce,
  },
};

// The two tables. The lift force is the normal force less the projectile's
// own zero-yaw drag, so it takes the projectile: its drag coefficient is
// not the G7 function itself, which is the drag of the G7 reference
// projectile, but the function times the form factor m/(C d²).
const overturningMoment = moore72CoefficientTable(geometry, "overturningMoment", { interpolation: "linear" });
const liftForce = moore72CoefficientTable(geometry, "liftForce", { projectile, interpolation: "linear" });
const formFactor = 0.0113 / (units.fromPoundsPerSquareInch(0.22) * d * d);
const atMachOne = moore72CoefficientsAt(geometry, 1);
const liftAtMachOne = liftForce.points.find(([mach]) => mach === 1)![1];
console.log(`\nForm factor of the projectile relative to G7: ${formFactor.toFixed(3)}`);
console.log(
  `At Mach 1: C_Na ${atMachOne.normalForceSlope.toFixed(3)}, G7 ${dragCoefficient({ kind: "g7" }, 1).toFixed(3)}, ` +
    `own C_D ${(atMachOne.normalForceSlope - liftAtMachOne).toFixed(3)}, C_La ${liftAtMachOne.toFixed(3)}`,
);

const span = (points: readonly (readonly [number, number])[]) =>
  `Mach ${points[0]![0]} to ${points[points.length - 1]![0]}`;
console.log("\nCoefficient tables, all estimated from the shape:");
console.log(`  overturning moment (Moore 1972):      ${span(overturningMoment.points)}`);
console.log(`  lift force (Moore 1972, own drag):    ${span(liftForce.points)}`);
console.log(`  spin damping (SPIN-73):               ${span(spinDamping.points)}`);
console.log(`  Magnus force (SPIN-73):               ${span(magnusForce.points)}`);

// A subsonic shot with the modified point-mass model and the yaw of repose
// of Bradley's form, which needs exactly these four tables. The muzzle
// velocity of 320 m/s is an illustrative choice that keeps the flight
// below Mach 1.18, where the tables end.
const shot: Shot = {
  projectile: { ...projectile, spin: { ...projectile.spin!, overturningMoment, liftForce } },
  atmosphere: { kind: "standard" },
  muzzleVelocity: 320,
  model: { kind: "modifiedPointMass", yawOfRepose: "bradley" },
};
console.log("\nSubsonic shot (illustrative: 320 m/s, right-hand 8 inch twist):");
for (const point of trajectory(shot, [100, 200, 300])) {
  console.log(
    `  ${point.range.toFixed(0).padStart(3)} m: Mach ${point.mach.toFixed(3)}, ` +
      `spin drift ${(100 * point.windage).toFixed(1)} cm, ` +
      `gyroscopic stability ${point.gyroscopicStability?.toFixed(2) ?? "-"}`,
  );
}

console.log("\nStill lacking for a spin-dependent trajectory model:");
console.log("  lift force and overturning moment above Mach 1.18: neither estimator gives them,");
console.log("    so a shot that starts faster needs measured tables above that");
console.log("  pitch damping from Mach 1.1 to 2.5: not provided by SPIN-73 for a boattailed body");
console.log("  yaw drag, the yaw term of the overturning moment and the pitch damping force:");
console.log("    not estimated; the six-degree-of-freedom model needs them");
console.log("\nResults are approximate simulations; verify before any real-world use.");
