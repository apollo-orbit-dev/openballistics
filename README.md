![OpenBallistics](assets/banner.png)

# OpenBallistics

**Open exterior ballistics for Rust and JavaScript, built for accuracy first.**
Three solver tiers, cited equations, honest error bars.

OpenBallistics is an exterior ballistics library for small arms, written in
Rust and usable from JavaScript and TypeScript through WebAssembly. It computes point-mass, modified point-mass and (optionally) six-degree-of-freedom trajectories from a drag model, a ballistic
coefficient and the state of the air, with every equation taken from a cited
source and every numerical step under error control.

## Why OpenBallistics

- **Spin drift from physics, not a fitted formula.** Go beyond point-mass:
  the modified point-mass and six-degree-of-freedom solvers produce spin
  drift, yaw of repose and aerodynamic jump from the forces on the bullet.
- **Every equation has a source.** Each one is traced to McCoy's *Modern
  Exterior Ballistics*, a public technical report or a published standard,
  and tested against published examples and closed-form results.
- **Answers come with error bars.** Monte Carlo, hit probability and an
  error budget show how far to trust a solution and which input to measure
  better.
- **It tells you when it's estimating.** Estimated and borrowed
  coefficients stay marked on the trajectory points, Monte Carlo results
  and error budgets computed with them, and nothing is extrapolated
  silently.
- **Real measured data included.** Spark-range measurements for ten
  military and match projectiles, ready to run.
- **True it to your rifle.** Fit muzzle velocity, ballistic coefficient and
  the drag curve to your observed impacts, with confidence intervals.
- **One engine everywhere.** Rust, Node, browsers and embedded targets,
  with native and WebAssembly results that agree to twelve digits.

## Features

- **Point-mass trajectories** (`openballistics::trajectory`): drag, gravity and
  wind in three dimensions, at any elevation. Results at the distances along
  the line of sight you ask for, landed on exactly rather than interpolated:
  horizontal range, height, height above the line of sight, windage,
  velocity, airspeed, Mach number, time of flight and kinetic energy.
- **Shot geometry**: inclined line of sight (uphill or downhill, integrated in
  the earth frame with no inclined-fire approximation), cant, sight height
  and lateral sight offset, and bore elevation and windage angles relative
  to the line of sight.
- **Zeroing**: the bore elevation and windage that hit a point at a given
  distance (with an optional offset), and the inverse, the near and far
  ranges where a given bore angle crosses the line of sight.
- **Wind**: constant, from compass or clock directions, piecewise constant in
  range (segment boundaries landed on exactly), linear in height between
  given heights, or any custom model through a trait. Vertical wind is
  supported.
- **Earth rotation** (`openballistics::effects`): the Coriolis acceleration
  from the full rotation vector for a given latitude and azimuth of the
  line of sight, at any elevation, switched on per shot.
- **Gravity** (`openballistics::gravity`): constant by default, or WGS 84
  normal gravity evaluated at the projectile's position along the path from
  the muzzle's latitude and height above the ellipsoid, in every trajectory
  model; `normal_gravity` gives its value at any point from −1 km to 100 km
  above the ellipsoid.
- **Spin and stability** (`openballistics::stability`): from the projectile's
  mass, moments of inertia, twist and aerodynamic coefficient tables, the
  spin rate is integrated along the path (spin damping at the local air
  density, airspeed and Mach number), and each output point reports the
  gyroscopic and dynamic stability factors of the linearized theory. A
  function gives the full linear theory for one state, including the exact
  epicyclic frequencies and damping exponents.
- **Modified point-mass trajectories** (`Model::ModifiedPointMass`): the lift,
  Magnus force and yaw drag due to the yaw of repose act on the path, so
  spin drift follows from the physics rather than an empirical formula.
  Three formulas for the yaw of repose (McCoy (9.56), the default, (9.57)
  and (9.61)); each output point reports the yaw of repose and its
  vertical and horizontal components. Coefficients may depend on the yaw
  (yaw drag, the yaw term of the overturning moment, and a Magnus moment
  table in Mach number and angle of attack).
- **Six-degree-of-freedom rigid-body trajectories** (`Model::SixDegreesOfFreedom`,
  behind the `six-dof` Cargo feature; always available in the JavaScript
  package): the axis direction and angular momentum are integrated with the
  position and velocity under the full aerodynamic force and moment system
  of McCoy (9.8) and (9.9), from a launch with optional initial yaw and
  tip-off rates. Epicyclic yawing, nonlinear coning, spin drift and
  aerodynamic jump come out of the motion. Each output point reports the
  angle of attack and its components, the axis vector and the angular
  velocity.
- **Aerodynamic jump** due to the wind across the bore at the muzzle, applied
  to the launch direction when switched on.
- **Lead** on a target crossing the line of sight at constant speed.
- **Muzzle velocity from propellant temperature**, from a user-supplied linear
  sensitivity or table.
- **Ballistic coefficients** that are constant or change with speed (velocity
  bands), and conversion of a ballistic coefficient between drag references.
- **Truing** (`openballistics::truing`, experimental): fit the muzzle
  velocity, a ballistic-coefficient scale factor and drag-curve corrections
  at chosen Mach numbers to observed heights, windages, velocities and
  times of flight from one or several shots, by weighted nonlinear least
  squares (Levenberg–Marquardt) with full trajectories of the shot's own
  model. Reports standard errors, covariance and correlation matrices and
  confidence intervals (normal, or Student-t when only relative
  uncertainties are known), and refuses parameters the data cannot
  determine. Also the ballistic coefficient from two measured velocities,
  and one correction of the ratio of the lift force to the overturning
  moment coefficient of a spinning projectile fitted to observed windages
  (spin drift), with a windage zero offset and a crosswind of stated
  uncertainty, the precision a set of observations can give computed
  beforehand, and the corrected table marked as fitted on every result
  computed with it.
- **Uncertainty analysis** (`openballistics::uncertainty`, experimental):
  Monte Carlo over normal or uniform uncertainties in muzzle velocity,
  ballistic coefficient, wind, temperature, pressure, humidity, aim, cant
  and range, with a caller-supplied random source (reproducible for a
  given seed); impact mean, covariance and percentiles; hit probability on
  a circular or rectangular target with Clopper–Pearson and Wilson
  intervals; sensitivities and elasticities by central differences; and a
  linearised error budget ranking each input's contribution. The
  aerodynamic coefficient tables of the modified point-mass and
  six-degree-of-freedom models can be made uncertain too (relative or
  absolute, constant or varying with Mach number, fully correlated or
  independent across Mach number, normal or uniform, shared between
  coefficients or not), so that spin drift comes with a band; samples the
  model rejects can be counted instead of ending the analysis, and
  samples that the linear theory calls unstable are flagged.
- **Statistical functions** (`openballistics::statistics`, experimental): the
  normal and Student-t distributions and quantiles, the regularized
  incomplete beta function and its inverse, and binomial confidence
  intervals.
- **Adaptive fourth-order Runge–Kutta integration** with step-doubling error
  control (default), or a fixed step.
- **Drag models** (`openballistics::drag`): tabulated drag coefficient versus
  Mach curves with validated input, shape-preserving cubic or linear
  interpolation, and no silent extrapolation; a constant drag coefficient;
  built-in reference drag functions from public sources (the G1 standard
  drag function; the G2, G5, G6, G7 and G8 standard drag functions,
  experimental; the Ingalls drag function and Miller's small-sphere drag
  function); and a trait for custom models.
- **Drag estimation from geometry** (`openballistics::estimation`): the
  zero-yaw drag coefficient and its components (head, skin friction,
  rotating band, boattail, base) from a projectile's dimensions, by
  McCoy's MC DRAG method, usable directly as a drag table.
- **Mass properties from geometry** (`openballistics::estimation`): mass,
  volume, centre of gravity and axial and transverse moments of inertia of
  an axisymmetric body built from straight and circular-arc profile
  segments, with inserts of other densities (core, penetrator, polymer
  tip) and cavities.
- **Spin damping, Magnus and pitch damping estimates**: empirical
  estimates of the spin damping, Magnus force, Magnus moment and pitch
  damping coefficients from geometry
  (`openballistics::estimation::spin73`, experimental): a partial port of
  SPIN-73 (Picatinny Arsenal Technical Report 4588, 1973), as a separately
  named option that nothing uses by default.
- **Lift and overturning moment estimates**: empirical estimates of the
  lift force and overturning moment coefficients below Mach 1.2 from
  geometry
  (`openballistics::estimation::moore72`, experimental): a partial port of
  the normal-force routine of F. G. Moore's NWL Technical Report TR-2796
  (1972), for bodies with a meplat, a cylinder and a conical boattail, as
  a separately named option that nothing uses by default. A rough estimate
  for small arms.
- **Miller stability rule** (`openballistics::empirical`, experimental):
  Don Miller's empirical estimate of the gyroscopic stability factor at the
  muzzle from the bullet's mass, diameter, length and twist, and of the
  twist for a chosen stability factor, with the Courtney–Miller form for
  plastic-tipped bullets. A fit to measured bullets, not a physical model,
  as a separately named option that nothing uses by default.
- **Reference projectile data** (the separate crate `openballistics-data`):
  the spark-range measurements of ten 7.62 mm, caliber .50 and 5.56 mm
  projectiles (one of them, the APIT M20, in two tracer states) from
  three public reports of the US Army Ballistic Research
  Laboratory, round by round as printed, with the measured mass
  properties and tables of the overturning moment and lift force
  coefficients at the tested Mach numbers.
- **Borrowed coefficients** (`openballistics-data`, experimental): the
  measured lift force and overturning moment coefficients of a reference
  projectile taken over for a similar bullet, the overturning moment
  transferred to the bullet's own centre of gravity, with the differences
  between the two bodies reported and the borrowed tables marked, so that
  trajectory points, Monte Carlo results and error budgets computed with
  them say that they rest on borrowed coefficients. A named approximation
  that nothing uses by default.
- **Atmospheres** (`openballistics::atmosphere`): the U.S. Standard Atmosphere,
  1976 (identical to the ICAO standard atmosphere to 32 km); a site
  atmosphere from measured station pressure, temperature and humidity (or
  dew point), with moist-air density from the CIPM-2007 equation, or from a
  density altitude; the Army Standard Metro atmosphere anchored at a firing
  site; a uniform atmosphere for idealised problems; and a trait for custom
  models. Density and speed of sound vary
  with altitude along the path.
- **Unit-safe quantities** (`openballistics::units`): every value carries its
  unit, is stored in SI, and converts exactly to the customary units used in
  shooting (inches, yards, feet per second, grains, MOA, milliradians, inches
  of mercury and others).
- **`no_std` support** (with `alloc`) and optional `serde` serialization.
- **JavaScript and TypeScript package** (`packages/openballistics`): built
  on a
  WebAssembly compilation of the library, for Node and browsers, with the
  same results as the native build.

## Installation

The crate is not yet published to crates.io. Add it from the repository:

```toml
[dependencies]
openballistics = { git = "https://github.com/apollo-orbit-dev/openballistics" }
```

Features: `std` (default), `serde`, and `six-dof` (the six-degree-of-freedom
model, off by default).

The reference projectile data are a separate crate in the same repository,
`openballistics-data` (features `std`, the default, and `serde`):

```toml
[dependencies]
openballistics-data = { git = "https://github.com/apollo-orbit-dev/openballistics" }
```

### JavaScript and TypeScript

The npm package is not yet published. Build it from the repository; this
needs Rust with the `wasm32-unknown-unknown` target,
[wasm-pack](https://github.com/rustwasm/wasm-pack) and Node 22.18 or later:

```sh
rustup target add wasm32-unknown-unknown
npm ci
npm run build
```

The package is in `packages/openballistics` and is an ES module with
TypeScript type definitions.

## Quick start

```rust
use openballistics::atmosphere::ArmyStandardMetro;
use openballistics::drag::DragTable;
use openballistics::trajectory::{BallisticCoefficient, Projectile, Shot};
use openballistics::units::{Angle, ArealDensity, Length, Mass, Velocity};

fn main() -> Result<(), openballistics::Error> {
    // A .45 pistol bullet: drag coefficient 0.205 up to Mach 0.85,
    // ballistic coefficient 0.161 lb/in², 230 grains.
    let drag = DragTable::new(&[(0.0, 0.205), (0.85, 0.205)])?;
    let bc = BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.161))?;
    let projectile = Projectile::new(drag, bc).with_mass(Mass::from_grains(230.0))?;

    let shot = Shot::new(
        projectile,
        ArmyStandardMetro::standard(),
        Velocity::from_feet_per_second(860.0),
    )
    .with_elevation(Angle::from_moa(12.59))
    .with_sight_height(Length::from_inches(0.56));

    let ranges: Vec<Length> = (0..=8).map(|i| Length::from_yards(25.0 * f64::from(i))).collect();
    for point in shot.trajectory(&ranges)? {
        println!(
            "{:>4.0} yd  {:>7.2} in  {:>6.1} ft/s",
            point.range.yards(),
            point.height_above_line_of_sight.inches(),
            point.velocity.feet_per_second(),
        );
    }
    Ok(())
}
```

Output:

```text
   0 yd    -0.56 in   860.0 ft/s
  25 yd     1.25 in   843.3 ft/s
  50 yd     0.00 in   827.0 ft/s
  75 yd    -4.42 in   811.0 ft/s
 100 yd   -12.14 in   795.3 ft/s
 125 yd   -23.30 in   779.9 ft/s
 150 yd   -38.03 in   764.9 ft/s
 175 yd   -56.47 in   750.1 ft/s
 200 yd   -78.78 in   735.6 ft/s
```

### TypeScript

```ts
import { type Shot, init, trajectory, units } from "openballistics";

await init();

const shot: Shot = {
  projectile: {
    drag: { kind: "table", points: [[0, 0.205], [0.85, 0.205]] },
    ballisticCoefficient: { value: units.fromPoundsPerSquareInch(0.161) },
    mass: units.fromGrains(230),
  },
  atmosphere: { kind: "armyStandardMetro" },
  muzzleVelocity: units.fromFeetPerSecond(860),
  elevation: units.fromMoa(12.59),
  sightHeight: units.fromInches(0.56),
};

const ranges = Array.from({ length: 9 }, (_, i) => units.fromYards(25 * i));
for (const point of trajectory(shot, ranges)) {
  console.log(
    `${units.toYards(point.range).toFixed(0).padStart(4)} yd  ` +
      `${units.toInches(point.heightAboveLineOfSight).toFixed(2).padStart(7)} in  ` +
      `${units.toFeetPerSecond(point.velocity).toFixed(1).padStart(6)} ft/s`,
  );
}
```

The output is the same table as the Rust example above.

## Core concepts

### Units

Public functions take and return unit types such as `Length`, `Velocity` and
`Angle`, never bare numbers with an implied unit. Values are stored in SI.
Conversion factors are exact where an exact definition exists (NIST SP 811).

In JavaScript every number passed to or returned by the package is in SI
units (metres, seconds, kilograms, radians, kelvin, pascals). The `units`
helpers (`units.fromYards`, `units.toInches`, `units.fromMoa` and so on) use
the same factors as the Rust types.

### Drag models and ballistic coefficients

A drag model gives the drag coefficient as a function of Mach number. A
ballistic coefficient C = m / (i d²) is referenced to a particular drag model
through the form factor i. The drag deceleration is ρ π C_D(M) Ṽ² / (8 C),
where Ṽ is the speed relative to the air (R. L. McCoy, *Modern Exterior
Ballistics*, Ch. 5 and 6). Drag tables are used at full resolution and are
never extrapolated beyond their Mach range.

Eight reference drag functions are built in, evaluated from the values
their public sources give:

- `drag::G1Drag` (`{ kind: "g1" }` in JavaScript): the G1 standard drag
  function (Projectile Type 1, the Gâvre Commission's function), for the usual
  G1 ballistic coefficient in lb/in². It is evaluated from all 2947 printed
  values of Table Ia, "Log G(v)", of the US Army Ordnance Department's
  *Exterior Ballistic Tables Based on Numerical Integration*, Vol. I, War
  Department Document No. 1107 (1924), a public-domain table of log₁₀ G
  against v²/100 (v in m/s). One printed value, at argument 9000, repeats its
  neighbour's and is left out as a misprint. log₁₀ G is interpolated through
  every printed value by a shape-preserving cubic in ln(v²/100), which keeps
  the slope continuous (linear interpolation of the rounded values makes the
  slope jump at every entry, which upsets the adaptive integrator's error
  control), and converted to a drag coefficient with the speed of sound
  1120.27 ft/s and the volume's standard density 1.2034 kg/m³. The function
  agrees with the G1 column of McCoy's Table 6.1 within 0.00056 at all 21 rows
  from Mach 0.5 to 4.0 and, by quadrature, with McCoy's G1 Siacci tables. It
  is defined from v = 10 m/s to about 1813.8 m/s (Mach 0.0293 to 5.312); above
  1200 m/s (Mach 3.514) the 1924 values are the table authors' extrapolation,
  used as printed (McCoy's tables agree with them there, at Mach 4.0 and 4000
  ft/s). Above Mach 0.207 the cubic differs from linear interpolation by at
  most 6.6 × 10⁻⁵ relative, less than the rounding of the printed values (1.15
  × 10⁻⁴); at lower speeds, where linear interpolation in v²/100 loses
  accuracy, the cubic in the logarithm still reproduces the table.
- `drag::G2Drag`, `G5Drag`, `G6Drag`, `G7Drag` and `G8Drag` (`{ kind: "g2" }`,
  `"g5"`, `"g6"`, `"g7"`, `"g8"` in JavaScript), experimental: the G2, G5,
  G6, G7 and G8 standard drag functions (Projectile Types 2, 5, 6, 7 and 8),
  for ballistic coefficients referenced to them, such as the G7 ballistic
  coefficients published for many long boattail rifle bullets. The tables
  are the US Army Ballistic Research Laboratory's standard drag functions as
  distributed by JBM Ballistics (jbmballistics.com), who state that they
  obtained them from BRL. They have not been checked against the original
  BRL table files, which are not publicly available. They agree with the
  coarse summary in McCoy's Table 6.1 at its 22 Mach numbers to its printed
  three decimals. All points are used as distributed (85, 76, 79, 84 and 78
  points, C_D to four decimals, Mach 0 to 5), interpolated in Mach number
  by a shape-preserving cubic, which keeps the slope continuous. Rebuilt
  from every second point, the cubic reproduces the omitted points better
  than linear interpolation for all five tables; the two differ mainly in
  the transonic drag rise (by up to 0.0075 in C_D, about 2.6 %), and in a G7 rifle
  trajectory to 1000 m by at most 6.3 × 10⁻⁵ in speed. The functions are
  defined from Mach 0 to 5 and may change if the BRL tables become
  available.
- `drag::IngallsDrag` (`{ kind: "ingalls" }` in JavaScript): the drag of the
  standard projectile of the Ingalls ballistic tables, from the seven-zone
  Mayevski–Zaboudski retardation law R = A vⁿ of J. M. Ingalls, *Ingalls'
  Ballistic Tables*, Artillery Circular M (revised 1917), p. IV. The law is
  converted to a drag coefficient with the Army Standard Metro density
  0.075126 lb/ft³ and speed of sound 1120.27 ft/s as printed in D. G.
  Miller's UCRL-52755 (1979). The circular itself states no density, and
  Miller's report also quotes 0.075283 lb/ft³ as the Ingalls standard
  density; with that value the function would miss the Ingalls column of
  McCoy's Table 6.1 by up to 0.0016. With the Standard Metro values it
  reproduces that column to its printed three decimals at every row up to
  Mach 3.0 (the rows at Mach 3.5 and 4.0 lie beyond 3600 ft/s and are
  refused). It is defined from Mach 0 to 3600/1120.27 ≈ 3.21 and, as
  printed, jumps by up to 0.46 % at its zone boundaries. It is applied in
  Mach similarity, so at non-standard temperatures results differ from
  classical hand computations with the Ingalls tables, which corrected for
  density only.
- `drag::SmallSphereDrag` (`{ kind: "smallSphere" }`): D. G. Miller's drag
  function for spheres 0.3 to 1 in. in diameter, ten linear segments
  C_D = a + b v (*Ballistics Tables for Spheres 7.5 to 25 mm (0.3 to 1 in.)
  in Diameter*, UCRL-52755, 1979, Table 1), from Mach 1/1120.27 to about
  4.0. It is not the same function as McCoy's sphere function G_SP.

Other reference drag functions, such as RA4, are not built in. Any such
table can be supplied as a `DragTable` (`{ kind: "table" }`).

### Drag estimation from geometry

`estimation::estimate_drag` estimates C_D0 at chosen Mach numbers from a
`ProjectileGeometry`: reference diameter, total and nose length, headshape
(cone to tangent ogive), boattail or flare, meplat and rotating band, with
a laminar/turbulent or fully turbulent boundary layer. It ports the
FORTRAN program of R. L. McCoy, *"MC DRAG" – A Computer Program for
Estimating the Drag Coefficients of Projectiles*, BRL Technical Report
ARBRL-TR-02293 (1981), and reproduces that report's published outputs.
The method is an empirical correlation for zero yaw, using sea-level air
at 15 °C for the Reynolds number. The report states its 1σ error as about
3 % at supersonic speeds, up to 11 % near Mach 0.95, and about 6 % at
subsonic speeds, and its range as Mach 0.5 to 5 and diameters 4 to
400 mm; inputs outside these are refused. Its published checks end at
Mach 4 (the supersonic head-drag fit covers Mach 1 to 4), so estimates
between Mach 4 and 5 are inside the stated range but unchecked. Noses
blunter than a hemisphere (thickness ratio τ = (1 − meplat)/nose length
above 2) are refused.

Mach numbers in the band from 1 to 1 + 0.37 τ^1.85 are also refused,
because the method's head drag there could not be verified against the
report. The band widens quickly with nose bluntness:

| Nose | τ | Band upper end (Mach) |
|---|---|---|
| Long secant ogive (L_N 3.2, meplat 0.05 cal) | 0.30 | 1.039 |
| 5.56 mm BRL-1 (L_N 3.0, pointed) | 0.33 | 1.048 |
| 0.30-in match bullet (L_N 2.4, meplat 0.06) | 0.39 | 1.065 |
| Ball-type bullet (L_N 1.9, meplat 0.1) | 0.47 | 1.093 |
| Blunt cone (L_N 0.97, meplat 0.2) | 0.83 | 1.261 |
| Round-nose pistol bullet (L_N 0.6, meplat 0.3) | 1.17 | 1.492 |
| Hemisphere (L_N 0.5) | 2.00 | 2.334 |

`DragEstimate::drag_table` turns the estimate into a drag table for a
trajectory. It refuses points on both sides of the band, which would fill
the band by interpolation rather than by the method;
`drag_table_interpolating_unverified_band` accepts that explicitly. The
estimate's uncertainty carries into the trajectory.

### Mass properties from geometry

The spin and stability outputs, the modified point-mass model and the
six-degree-of-freedom model need the projectile's mass, axial and
transverse moments of inertia and (for the aerodynamic moments) its centre
of gravity. `estimation::Body` computes them from the shape. A `Profile`
is the outline r(x) of a solid of revolution, built from straight lines
(cylinders, cones, steps) and circular arcs (ogives, fillets); a `Body` is
an outer profile with a density, plus inserts of other densities and
cavities, each given by its own profile. `Body::mass_properties` returns
the mass, the volume of material, the centre of gravity, and the moments
of inertia about the axis and about a transverse axis through the centre
of gravity, ready for `SpinProperties::new`.

Parts are added in order from the outside in: jacket, then core, then
whatever sits inside the core; a cavity, then a plug or tip seated in that
cavity. Each insert or cavity must lie inside the outer profile and inside
every earlier insert or cavity it enters; it may span several of them
along the axis, as a polymer tip does when it fills the nose of the jacket
and its stem reaches into the front of the core. A part that crosses
another part's surface is refused, so a recess the tip sits in must be
part of the core's own profile. `Profile::radius_at` gives the radius of a
profile at any x, so that one part can be made to follow another's
surface.

The integrals are evaluated without approximation of the profile:
straight segments by closed formulas and arcs by Gauss–Legendre quadrature
whose truncation error is below the rounding of a double. For a solid body
of ordinary shape (lines, and arcs from a hemisphere to an ogive of any
radius) each result is accurate to about 1e-14 relative. Three cases are
less accurate because the answer itself is that sensitive to the numbers
given: a body that is mostly cavity or a thin shell (the error grows as
the envelope over the material left; less than 1e-12 left is refused); an
arc whose chord is nearly its diameter, for which two end points and a
radius are a poor description (about 2e-13 when the chord is 1e-6 of the
radius short of the diameter, 7e-11 at 1e-12 short; an exact semicircle is
unaffected); and a body placed far from x = 0 (1000 lengths away costs
about three digits). Beyond that, the results are as good as the
dimensions and densities supplied, and no better. A homogeneous
body (one density throughout) is an approximation of a jacketed bullet:
for the three 7.62 mm match bullets measured in R. L. McCoy, *The
Aerodynamic Characteristics of 7.62mm Match Bullets*, BRL Memorandum
Report BRL-MR-3733 (1988), homogeneous bodies drawn from the report's
dimensioned sketches and scaled to the measured mass gave the axial moment
of inertia within 3.5 % of the measured value, the transverse moment 3 to
20.5 % above it and the centre of gravity within 0.13 calibres of it, the
worst being a hollow-point bullet (a test asserts these ranges). Model the
jacket, core, tip and cavities when that matters.

`Profile::from_geometry` builds the profile of the body a drag-estimator
`ProjectileGeometry` describes (nose arc from the headshape parameter,
cylinder, boattail or flare), and `MassProperties::scaled_to_mass` rescales
a result to a weighed mass, which is exact when the ratios between the
parts' densities are right.

### Spin damping, Magnus and pitch damping estimates from geometry (SPIN-73)

`estimation::spin73::estimate_coefficients` (experimental) estimates four
aerodynamic coefficients of a spin-stabilised body from a
`Spin73Geometry`: total length, nose length, boattail length and centre of
gravity, all in calibres. It is a partial port of the program listed in
R. H. Whyte, *SPIN-73, An Updated Version of the SPINNER Computer
Program*, Picatinny Arsenal Technical Report 4588 (November 1973).

**This is an empirical fit published in 1973, not a physical model**:
polynomials in the body's proportions, fitted by least squares to
firing-range data at 17 fixed Mach numbers from 0.01 to 5. Nothing in the
library uses it by default; it acts only where you call it and pass its
tables on.

| Output | Provided |
|---|---|
| Spin damping moment coefficient C_lp | all 17 Mach numbers |
| Magnus force coefficient C_Npα | all 17 Mach numbers |
| Magnus moment coefficient C_Mpα at small yaw, and the Magnus centre of pressure | bodies of at most 6 calibres only |
| Pitch damping sum C_Mq + C_Mα̇ | square base: all 17 Mach numbers; boattail: Mach 0.01 to 1.05 and 3 to 5 only |

What is not provided, and why. The listing in the available copy of the
report is partly illegible, and part of the method could not be recovered
from it: some constants of the correction applied to the Magnus centre of
pressure of bodies longer than 6 calibres, and one of the two boattail
constants of the pitch damping from Mach 1.1 to 2.5. Those outputs are
absent (`None`), and a table over them is refused with
`Error::Spin73CoefficientWithheld`; no constant is reconstructed or filled
in. The rest of the report's program (axial and normal force, overturning
moment, yaw drag, the Magnus moment at larger yaw) is not ported for the
same reason. So this module does not make a spin-dependent trajectory
runnable from geometry alone: the lift force and overturning moment
coefficients must still come from elsewhere.

Conventions. The report normalises spin and pitch rates as pd/2V and
qd/2V; this library uses pd/V and qd/V, so every coefficient returned is
half the report's (`report_rows` gives the report's own numbers for
comparison with its tables). What the conversions rest on:

- Magnus moment and pitch damping: the factor ½ and the sign are
  reproduced by a check: with the halved values, the linear theory gives
  the stability and damping factors the report prints for one of its
  sample cases (its Table 14). That check is conditional: the inputs of
  that case include five with digits that are doubtful in the available
  copy (total, nose and boattail lengths, diameter, axial inertia). The
  damping factors also depend on the air density, which the table echoes
  rounded to five decimals; that part of the check holds for densities
  inside the rounding of that echo, not at the echoed value itself.
- Spin damping: the factor ½ follows from the report's printed definition
  of its coefficient, and the factor and the sign are reproduced by the
  dynamic stability factors the report prints for the same sample case
  (its Table 14, the one sample case with mass properties), conditionally
  on the same doubtful input digits.
- Magnus force: the factor ½ follows from the report's printed definition;
  the report states no sign convention, and the sign is inferred from the
  report's relation between the Magnus moment, its centre of pressure and
  the Magnus force. The Magnus force is used by the Bradley and
  Lieske–Reiter yaw of repose of the modified point-mass model and by the
  six-degree-of-freedom model.
- The report does not say whether its damping moment coefficient is C_Mq
  alone or the sum C_Mq + C_Mα̇; it is taken as the sum, by its role in
  the report's stability formulas.

The Magnus moment is the small-yaw value: the report labels it the "zero
yaw" coefficient and its program uses it as such, and it labels the
centre of pressure from which the moment is formed as the one "at 1° yaw
or less". It says nothing about larger yaw: in the report's own sample
outputs the value at 5° can have the opposite sign (−.479 at zero yaw
against +.193 at 5° for its Table 2 at Mach 0.01, in the report's
normalisation).

Accuracy as the report states it (its Table 1), in its own normalisation:
a probable error of 3.0 for the damping moment coefficient and 0.12 to
0.18 for the Magnus moment coefficient. For scale, in the same
normalisation, the clearly legible values of the report's sample output
for a 175 mm shell (its Table 14, p. 65) run from −12.101 to −20.259 for
the damping moment coefficient and from −.339 to +.763 for the Magnus
moment coefficient, so the Magnus moment error is as large as typical
values. It gives none for the spin damping or
the Magnus force and none above Mach 2.5; the constants
`PITCH_DAMPING_PROBABLE_ERRORS` and `MAGNUS_MOMENT_PROBABLE_ERRORS` hold
the table. The report's comparison cases are thirteen projectiles of
20 mm to 175 mm, 3.8 to 10 calibres long, with noses of 1.6 to 5.5 calibres and
boattails up to 1 calibre; it does not state the calibre range of its
data and shows no small-arms case. `Spin73Estimate::warnings` marks a
geometry outside those spans (every rifle bullet, by its calibre). Bodies
outside the report's dimension limits (total length 2.5 to 10, nose 1.2 to
5.5, boattail 0 to 2 calibres) are refused. The report also limits the
meplat diameter (0.35 calibre; its comparison cases reach 0.26) and the
rotating band diameter (1.06 calibres; comparison cases to 1.05). Neither
enters these coefficients, and `Spin73Geometry::new` does not take them,
so it cannot check them: state them with `with_meplat_diameter` and
`with_band_diameter` (or build the geometry with `from_geometry`, which
carries them over) to have them refused beyond the limits and warned
beyond the comparison cases.

`Spin73Estimate::nodes` gives the values at the 17 Mach numbers, which is
all the method defines. `coefficient_table` and `apply_to` turn them into
tables for `SpinProperties`; **the values between the 17 Mach numbers are
this library's interpolation, not part of SPIN-73**, and the grid is
coarse above Mach 2. `apply_to` sets only the tables you name. A table
never spans Mach numbers where the coefficient is not provided: for the
pitch damping of a boattailed body `coefficient_table` is an error and
`coefficient_table_between` builds one table for Mach 0.01 to 1.05 and
another for Mach 3 to 5, neither of which answers in between. No table
is extrapolated below its first or above its last Mach number.

In JavaScript, `estimateSpin73(geometry)` returns the same estimate as a
plain object (`null` where a coefficient is not provided) and
`spin73CoefficientTable(geometry, coefficient, options)` returns one
coefficient as a table for a shot's `spin`; asking for a table over Mach
numbers where the coefficient is not provided throws a `NotAvailableError`
of kind `Spin73CoefficientWithheld`. Both are experimental, and
everything above applies to them:

```ts
import { estimateSpin73, init, spin73CoefficientTable } from "openballistics";

await init();
const geometry = { referenceDiameter: 0.155, totalLength: 5.5, noseLength: 2.8, boattailLength: 0.5, centerOfGravity: 3.4 };
const estimate = estimateSpin73(geometry);
console.log(estimate.nodes[0], estimate.availableMachRanges.pitchDamping);
const spinDamping = spin73CoefficientTable(geometry, "spinDamping");
```

### Lift and overturning moment estimates below Mach 1.2 (Moore 1972)

`estimation::moore72::estimate_coefficients` (experimental) estimates, at
zero yaw and from Mach 0 to 1.18, the normal-force coefficient slope of a
body, its centre of pressure and the pitching moment slope about the nose,
and from them the two tables this library's spin-dependent models use: the
overturning moment coefficient about the centre of gravity and the lift
force coefficient. It is a partial port of the empirical normal-force
routine (`NORMFO`) of the program listed in F. G. Moore, *Body Alone
Aerodynamics of Guided and Unguided Projectiles at Subsonic, Transonic and
Supersonic Mach Numbers*, NWL Technical Report TR-2796, U.S. Naval Weapons
Laboratory (November 1972).

**This is an empirical fit to artillery shells published in 1972, not a
physical model**: a fitted nose term, and afterbody and boattail terms read
from tables drawn through data for a few shells of 5 inch to 175 mm.
Nothing in the library uses it by default; it acts only where you call it
and pass its tables on. Results are approximate and must be verified before
any real-world use.

What is offered, and what is not. The estimator is offered for one class
of body: a nose that starts at a flat meplat and rises to the cylinder, one
cylindrical afterbody (at most 8 calibres), and one conical boattail. That
is the class of the one sample case the report prints, against which the
port is checked. A `Moore72Geometry` is built from an exact `Profile`
(`from_profile`), from the drag estimator's `ProjectileGeometry`
(`from_geometry`), from a table of points (`from_points`), or from the
numbers the method reads (`new`). Any other body is refused with
`Error::Moore72GeometryWithheld`, which names what was found: a
sharp-pointed nose, a rounded nose cap, a nose of more than one segment, no
boattail, no cylinder, a flare, a boattail that is not one cone or is
shallower than one degree, a rotating band or any other step. Nothing is
estimated in their place. Also not given: anything above Mach 1.18, the
drag, any dependence on yaw, and every coefficient that depends on spin or
pitching rate.

The two conversions from the report's output are exact. The overturning
moment about the centre of gravity is the moment about the nose plus the
normal force times the distance of the centre of gravity from the nose.
The lift force slope at zero yaw is C_Lα = C_Nα − C_D0, where C_D0 is
**the projectile's own zero-yaw drag coefficient**. A drag model alone
does not give it: a standard drag function such as G7 is the drag of its
reference projectile, and the projectile's own coefficient is that times
its form factor. `lift_force_table` therefore takes the `Projectile` the
trajectory is computed with and uses `Projectile::own_drag_coefficient`,
C_D,ref(M) m/(C d²) with the ballistic coefficient C and the mass and
diameter of the spin properties: the same drag the trajectory applies
(`ownDragCoefficient` in JavaScript). With a velocity-banded ballistic
coefficient the drag at a Mach number depends on the speed of sound,
which the call then requires, and the table is exact for that speed of
sound only. The drag coefficient is 10 to 30 % of the
normal-force slope, so a lift table depends on the drag description to
that extent and belongs to the projectile it was made with.

The lift table covers the part of Mach 0 to 1.18 that the drag model
covers: it starts at the drag model's lowest Mach number when that is
above 0 (the G1 function starts near Mach 0.03), and the table's
`mach_range` says so. Nothing is extrapolated, and nothing is lost: a
trajectory fails with an out-of-range error where its Mach number leaves
the drag model's range in any case.

At each Mach number of the lift table its value is exactly the estimated
normal-force slope less the projectile's own drag coefficient there. The
table holds the Mach numbers of the estimate and, in addition, the Mach
numbers at which the drag model changes piece (the points of a drag
table, the zone limits of the Ingalls and small-sphere laws; a drag model
states them through `DragModel::mach_nodes`). Between its Mach numbers
the table interpolates, and the equality holds to these measured figures
for a 7.62 mm bullet body: with a linearly interpolated drag table in a
linear lift table the drag is reproduced exactly, leaving the resampling
of the normal force described below; with the G7 function at a form
factor of 1.195 the largest difference is 0.00006 (linear) and 0.000015
(monotone cubic), with G1 0.000015 and 0.00001; a linearly interpolated
drag table in a monotone cubic lift table has its corners rounded, by
0.0002 for a curve with a sharp transonic rise, so use linear
interpolation for the lift table of a linearly interpolated drag curve.

The rounding of corners by a monotone cubic lift table grows with the
corner and has no bound: a ramp of 0.1 in the drag coefficient over a
millionth of a Mach number is missed by 0.009. A linear lift table
reproduces the same drag to rounding.

Where the projectile's drag steps inside the table, at a velocity band
bound between different ballistic coefficients or at a zone limit of the
Ingalls or small-sphere law, the lift steps with it. (Two rules decide the
details: drag coefficients at two neighbouring `f64` Mach numbers that
differ by more than rounding are a step, and a table that is not linear
leaves out a Mach number closer than 1.5e-11 to the one before it; the API
documentation of `lift_force_table` gives the figures.) The table then holds both sides of the step and is given
with linear interpolation only; the monotone cubic rule, which would bend
the table beside the step, is refused with `Error::Moore72LiftForceStep`.
The library sees only the steps a drag model reports: a custom `DragModel`
whose value steps must return both sides of each step, as two neighbouring
`f64` values, from `mach_nodes`, or its lift table is wrong near the step
by up to the size of the step under either rule. A `CorrectedDrag` (what
drag-curve truing returns) over a linearly interpolated base is a parabola
between its Mach numbers, which a linear lift table does not reproduce
exactly (measured: 0.0000006 for corrections of 2 to 4 % on a test curve).

Two deliberate departures from the printed listing, both documented with
their size in the module:

- One table entry is printed without its decimal point (`115`, between 0
  and 0.16). The library uses 0.115, which fits the neighbouring entries
  and the report's figure. The report's own sample output is reproduced
  only if the program ran with that entry acting as about zero (the seven
  printed values that depend on it are all matched only for a value
  between −0.002 and +0.006). So for an afterbody shorter than 1.5
  calibres, between Mach 0.6 and 1.18, the library differs from the
  program as it ran. In the normal-force slope the difference is at most
  0.005 for an afterbody of 1 to 1.5 calibres (0.0010 for the report's
  sample body, at Mach 0.8). Below 1 calibre it grows quickly: 0.054 at
  0.75 calibre, 0.115 at 0.5 calibre and at most 0.133 at 0.34 calibre,
  all at Mach 0.8. The 0.115 at 0.5 calibre is 5 % of a normal-force slope
  of 2.3, 7 % of a slope of 1.6 and 11.5 % of a slope of 1.0: the smaller
  the body's normal-force slope, the larger the share. The program as it ran did not simply omit
  the term there: with the entry at zero its afterbody term at Mach 0.8
  is negative for an afterbody shorter than 0.5 calibre (−0.055 at 0.25
  calibre).
- The nose volume and the slope at the end of the nose are exact, instead
  of coming from the program's grid of body points, so the result has no
  mesh parameter. For the report's sample body the pitching moment slope
  differs by 0.0001 to 0.0011.

A rule of the method to know: the program's listing takes one degree off
the boattail angle and limits the result to five degrees. A boattail
steeper than about six degrees, which is every usual small-arms boattail,
is computed as one of five whatever its angle, and the estimate carries a
`BoattailAngleLimited` warning. (The report's text, p. 25, explains the
rule by the boundary layer on the boattail and names slightly different
figures: six degrees before separation and a quarter to half a degree
for the displacement thickness.)

Accuracy. The report gives no error statistics for this routine. In words
it claims force coefficients to about ninety percent or better for most
configurations (pp. 23 and 26) and calls the agreement for its 5 inch
shells fair (p. 24); those are statements about artillery shells. Compared
for this library with the spark-range measurements of six small-arms
bullets in `openballistics-data` (three 7.62 mm, three caliber .50), with
bodies taken from the reports' sketches and the lift formed with the drag
coefficient measured on the same rounds, the estimate relative to the
measurement is:

| Coefficient | Mach | Points | Mean | Rms | Range |
|---|---|---|---|---|---|
| Lift force slope | 0.55 to 1.05 | 12 | 0 % | 14 % | −33 % to +20 % |
| Lift force slope | 1.05 to 1.16 | 7 | −19 % | 21 % | −36 % to −7 % |
| Overturning moment slope | 0.55 to 1.05 | 16 | +6 % | 11 % | −7 % to +27 % |
| Overturning moment slope | 1.05 to 1.16 | 7 | +23 % | 24 % | +13 % to +36 % |

The drag in the lift rows is each round's drag at its own yaw, because
those reports give the yaw drag as plotted curves only and the rounds
cannot be reduced to zero yaw with printed numbers. That drag is higher
than the zero-yaw drag and lowers the estimated lift; how much of the lift
disagreement it accounts for is not established by the data. Only 6 of
the 19 points have more than one round; with the lowest drag among the
rounds of each point instead of their mean, the rms below Mach 1.05 is
13.9 % instead of 14.4 %. That is a lower limit on the effect, not a
bound, because the lowest round is still at yaw: the point furthest off
(−33 %) rests on two rounds at 14 and 18 degrees of yaw. The other
projectiles of `openballistics-data` are
outside the class the estimator is offered for, or have no measurement to
compare.

So for small arms this is a **rough estimate**: within about 10 to 15 %
below Mach 1.05, and biased above it, where the overturning moment is too
high (which makes a computed gyroscopic stability factor too low by the
same proportion) and the lift too low. Six bullets are a small sample and
these figures are not a calibrated error distribution. Every estimate
carries an `AboveSampleMachSpan` warning, because above Mach 1.05 no
printed result of the report checks the port either. **Where measured
coefficients exist, use them.**

```rust
use openballistics::drag::{G7Drag, Interpolation};
use openballistics::estimation::moore72::{
    Moore72Coefficient, Moore72Geometry, estimate_coefficients,
};
use openballistics::estimation::{Curvature, Profile};
use openballistics::stability::{SpinProperties, Twist};
use openballistics::trajectory::{BallisticCoefficient, Projectile};
use openballistics::units::{ArealDensity, Length, Mass, MomentOfInertia};

fn main() -> Result<(), openballistics::Error> {
    // A secant-ogive nose from a meplat, a cylinder and a boattail.
    let d = Length::from_millimeters(7.82);
    let profile = Profile::builder(0.0 * d, 0.09 * d)
        .arc_to(2.16 * d, 0.5 * d, 7.0 * d, Curvature::Convex)
        .line_to(3.45 * d, 0.5 * d)
        .line_to(4.19 * d, 0.3762 * d)
        .build()?;
    // Centre of gravity 2.39 calibres aft of the meplat.
    let geometry = Moore72Geometry::from_profile(&profile, 2.39 * d)?;
    let estimate = estimate_coefficients(&geometry);

    // The projectile as its trajectory is computed (illustrative values):
    // the lift force needs its drag, which is G7 times its form factor.
    let spin = SpinProperties::new(
        Mass::from_grams(11.3),
        d,
        MomentOfInertia::from_kilogram_square_meters(7.2e-8),
        MomentOfInertia::from_kilogram_square_meters(7.4e-7),
        Twist::right_hand(Length::from_inches(12.0))?,
    )?;
    let projectile = Projectile::new(
        G7Drag::new(),
        BallisticCoefficient::new(ArealDensity::from_pounds_per_square_inch(0.22))?,
    )
    .with_spin(spin);
    let projectile = estimate.apply_to(
        projectile,
        &[Moore72Coefficient::OverturningMoment, Moore72Coefficient::LiftForce],
        None,
        Interpolation::Linear,
    )?;
    if let Some(spin) = projectile.spin() {
        if let (Some(moment), Some(lift)) = (spin.overturning_moment(), spin.lift_force()) {
            println!("{} {}", moment.coefficient(0.9)?, lift.coefficient(0.9)?);
        }
    }
    Ok(())
}
```

The tables are never extrapolated: a trajectory that needs them above
Mach 1.18 fails with an out-of-range error unless you join them with
tables from another source there. Between the Mach numbers of the estimate
(`moore72::MACH_NUMBERS`: 1162 of them, every 0.00125, closer near Mach 1
and on both sides of each Mach number where the method changes slope) a
table gives this library's interpolation. Measured over 52 128 bodies of
the offered class with both interpolation rules, it stays within 0.00003
of the method in the normal-force slope and within 0.0003 in the
overturning moment slope; the latter grows with the distance from the
centre of gravity to the far end of the body and was largest for a body
of 15 calibres with its centre of gravity at the nose. `coefficients_at`
evaluates the method at any Mach number. `Moore72Estimate::apply_to` puts
the tables into the spin properties of a `Projectile`, only the ones you
name. With the SPIN-73 estimates this
covers the tables of the modified point-mass model for a flight that stays
below Mach 1.18; the `moore72_coefficients` example shows the combination
and lists what is still lacking.

In JavaScript, `estimateMoore72(geometry)` returns the estimate as a plain
object, `moore72CoefficientsAt(geometry, mach)` evaluates one Mach number,
and `moore72CoefficientTable(geometry, coefficient, options)` returns the
`"overturningMoment"` or `"liftForce"` table for a shot's `spin`
(`options.projectile`, the projectile with its drag model, ballistic
coefficient and spin properties, is required for the lift, and
`options.speedOfSound` with velocity bands). The default interpolation of
the table is `"monotoneCubic"`, and for a lift table that default
**throws** (an `InvalidInputError` of kind `Moore72LiftForceStep`) when the
projectile's drag steps inside the table: with a velocity-banded ballistic
coefficient whose bound falls inside it, and with the `"ingalls"` or
`"smallSphere"` drag model. Pass `interpolation: "linear"` there. The geometry is an object with a
`kind` of `"profile"`, `"geometry"`, `"points"` or `"dimensions"`. A body
outside the offered class throws a `NotAvailableError` of kind
`Moore72GeometryWithheld`. All are experimental, and everything above
applies to them:

```ts
import { estimateMoore72, init, moore72CoefficientTable } from "openballistics";

await init();
const d = 0.00782;
const geometry = {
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
} as const;
console.log(estimateMoore72(geometry).warnings);
const overturningMoment = moore72CoefficientTable(geometry, "overturningMoment");
// Illustrative values. The lift needs the projectile's own drag.
const projectile = {
  drag: { kind: "g7" },
  ballisticCoefficient: { value: 154.7 },
  spin: {
    mass: 0.0113,
    diameter: d,
    axialMomentOfInertia: 7.2e-8,
    transverseMomentOfInertia: 7.4e-7,
    twist: { length: 0.3048, direction: "right" },
  },
} as const;
// With velocity bands, or the "ingalls" or "smallSphere" drag model, add
// interpolation: "linear" (and speedOfSound for bands).
const liftForce = moore72CoefficientTable(geometry, "liftForce", { projectile });
```

### Reference projectile data

The crate `openballistics-data` holds the measurements of three reports by
R. L. McCoy of the US Army Ballistic Research Laboratory, all approved for
public release: *The Aerodynamic Characteristics of 7.62mm Match Bullets*
(BRL-MR-3733, 1988), *The Aerodynamic Characteristics of .50 Ball, M33, API,
M8, and APIT, M20 Ammunition* (BRL-MR-3810, 1990) and *Aerodynamic and
Flight Dynamic Characteristics of the New Family of 5.56mm NATO Ammunition*
(BRL-MR-3476, 1985). Projectiles are named as the reports print them.
There are three levels:

- `ReferenceProjectile::rounds`: every round of the reports' tables as
  printed (Mach number, yaw, aerodynamic coefficients, flight motion
  parameters). A cell is a printed number with its number of decimals, a
  cell the report leaves empty, or a cell that cannot be read in the
  scanned report; nothing is filled in. Notes record damaged digits and
  printed oddities.
- `ReferenceProjectile::physical_characteristics`: the measured mass,
  reference diameter, centre of gravity and moments of inertia, converted
  exactly to SI units. `ReferenceProjectile::external_shape` (experimental)
  gives the dimensions of the report's dimensioned sketch in calibres:
  total length, nose length, ogive radius, meplat diameter, boattail length
  and boattail angle. These are six numbers of a drawing, not a profile,
  and a dimension a sketch does not give is absent.
- `ReferenceProjectile::nodes`, `coefficient_table` and `spin_properties`:
  the overturning moment coefficient C_Mα and the lift force coefficient
  C_Lα against Mach number, as "measured nodes". A node is a single round
  or the arithmetic mean of repeat shots (rounds whose Mach numbers lie
  within 0.05 of their neighbour in order of Mach number, so a chain of
  such rounds is one node), and reports how many rounds it holds, which
  ones, their lowest and highest values and the largest yaw among them.
  Tables interpolate linearly between the nodes, across gaps of up to
  0.86 Mach, and are not extrapolated.

| Projectile | Report | Rounds | Nodes C_Mα / C_Lα | Mach range of the nodes (C_Mα) | Yaw treatment |
|---|---|---|---|---|---|
| M118 Match | BRL-MR-3733 | 11 | 5 / 4 | 0.80 to 2.19 | C_Mα reduced to zero yaw |
| 190 Grain Sierra Matchking | BRL-MR-3733 | 12 | 8 / 7 | 0.66 to 2.21 | C_Mα reduced to zero yaw |
| 168 Grain Sierra International | BRL-MR-3733 | 16 | 6 / 6 | 0.73 to 2.21 | C_Mα reduced to zero yaw |
| Ball, M33 | BRL-MR-3810 | 16 | 10 / 9 | 0.55 to 2.65 | range values below 6° of yaw |
| API, M8 | BRL-MR-3810 | 24 | 8 / 7 | 0.69 to 2.64 | range values below 6° of yaw |
| APIT, M20 (Burnt Tracer) | BRL-MR-3810 | 12 | 10 / 8 | 0.71 to 2.31 | range values below 6° of yaw |
| APIT, M20 (Live Tracer) | BRL-MR-3810 | 14 (drag only) | none | | |
| Ball, SS-109 | BRL-MR-3476 | 12 | 5 / 4 | 0.74 to 2.63 | as printed |
| Ball, M855 | BRL-MR-3476 | 7 | 5 / 5 | 0.67 to 2.72 | as printed |
| Tracer, L110 | BRL-MR-3476 | 7 | 2 / 2 | 1.89 to 2.54 | as printed |
| Tracer, M856 | BRL-MR-3476 | 9 | 5 / 4 | 0.76 to 2.57 | as printed |

The yaw treatment differs because the reports do. BRL-MR-3733 prints the
cubic overturning moment coefficient C_2 of each bullet, so each round's
C_Mα is reduced to zero yaw, C_Mα0 = C_Mα − C_2 δ_e², before averaging;
`Round::effective_squared_yaw` and `Round::zero_yaw_overturning_moment`
give the two steps for every round. BRL-MR-3476 reports no significant
dependence of C_Mα or C_Lα on yaw, so the printed values are used.
BRL-MR-3810 found a dependence for both but gives its cubic coefficients
as plots only, and no plot is read off: the nodes use the printed range
values of the rounds below 6° of yaw and say so (`YawReduction`). C_Lα of
BRL-MR-3733 is used as printed (no significant dependence reported).
Every equation and its source are in the API documentation of the method
concerned.

Two numbers in the forming of nodes are choices of this library and are
printed in no report; both are public constants. `REPEAT_SHOT_MACH_WIDTH`
(0.05) is the largest gap in Mach number between neighbouring rounds that
still joins them into one node; it separates the groups of repeat shots
that were fired at each nominal Mach number.
`RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES` (6°) is the yaw below which a
caliber .50 round is used; it was chosen because the tables of BRL-MR-3810
have no round between 5.00° and 7.34°, so any limit between those gives
the same nodes. Every node names its rounds, so other choices can be
applied to them.

The caliber .50 nodes are therefore biased by yaw: C_Mα low and C_Lα
high. The size of the bias is not known. It can be bounded only on the
assumption that the report's cubic yaw model holds, with cubic
coefficients no larger than the extreme ordinates of the report's plots:
at most 0.16 in C_Mα (at most 5.1 % of a node). For C_Lα the report does
not say which squared yaw belongs to a range value, so the figure
depends on that choice as well: at most 0.21 (up to 13.7 % of a node,
because C_Lα is the smaller number) if it is the effective squared yaw
used for the moment, and at most 0.29 (up to 17.2 %) with the largest of
five squared yaws that can be formed from the printed yaw amplitudes of
each round; `YawReduction::RangeValuesBelow` lists them. In plain terms,
the caliber .50 C_Lα nodes that contain rounds above about 3° of yaw
(seven of the twenty-four) can be several percent too high, and the worst
of them possibly more than ten percent.
`CoefficientNode::largest_total_yaw` gives the largest yaw of a node's
rounds, so that such nodes can be left out.

These are measurements, and they scatter as measurements do: most nodes
are single rounds, the tables follow that scatter, and they cover only the
Mach numbers that were fired. Nothing is fitted, smoothed or estimated.
**No trajectory model runs on these data alone.** The reports contain no
spin damping coefficient, no Magnus force and no pitch damping force, and
the crate offers no drag model. `spin_properties` gives the gyroscopic
stability factor and the aerodynamic jump at once; for a trajectory the
caller must supply, from another source:

- for the modified point-mass model with the classical yaw of repose: a
  zero-yaw drag model and the spin damping coefficient C_lp;
- for the Bradley yaw of repose: also the Magnus force coefficient C_Npα;
- for the Lieske–Reiter yaw of repose: also C_Npα and the Magnus moment
  coefficient C_Mpα;
- for the six-degree-of-freedom model: C_lp, C_Npα, the pitch damping
  force and moment, C_Mpα, the yaw drag and the yaw term of the
  overturning moment.

The printed drag, Magnus moment and pitch damping values of each round are
available from `rounds`, at the yaw of the round; the yaw drag
coefficients that BRL-MR-3476 states (`yaw_drag_coefficient`) and C_2
(`overturning_moment_cubic_coefficient`) are available as printed.

The data add about 37 kB (gzipped) to the WebAssembly module of the
JavaScript package.

### Borrowing coefficients from a similar reference projectile

`ReferenceProjectile::borrow_for` (crate `openballistics-data`,
experimental) takes the measured lift force and overturning moment
coefficients of a reference projectile for a bullet that has no
measurements of its own. **It is a named approximation, never a default:
the coefficients are another projectile's.** That the two projectiles are
similar enough is the caller's claim. The library does not verify it, does
not choose the reference and refuses nothing; it reports the differences
between the two bodies and says what it does not know.

What is done, and only this:

| Quantity | Source |
|---|---|
| Lift force coefficient C_Lα | the reference's measured nodes, unchanged |
| Normal force coefficient C_Nα | C_Lα plus the reference's own drag coefficient at the same rounds (McCoy, *Modern Exterior Ballistics*, (13.72)); the drag is the printed range value, measured at the yaw of the rounds |
| Overturning moment coefficient C_Mα | the reference's measured nodes, transferred to the caller's centre of gravity: C_Mα + Δ C_Nα (McCoy, Table 2.1) |
| Shift Δ | the caller's centre of gravity minus the reference's, both in calibres from the nose tip, positive toward the tail |
| Everything else (mass, moments of inertia, drag, spin damping, Magnus and pitch damping coefficients) | the caller's own; nothing is taken from the reference |

The transfer is exact for two bodies of one external shape that differ
only in the place of the centre of gravity. For a different shape nothing
is exact: no correction for length, nose, boattail, diameter or Reynolds
number is made, and laying the nose tips on one another to form Δ is a
choice. The caller describes the bullet as an `OwnProjectile` (the
`ProjectileGeometry` of the drag estimator and the centre of gravity from
the base); `BorrowedCoefficients::differences` returns the differences in
total length, nose length, ogive radius, meplat diameter, boattail length
and angle, the ratio of the diameters and the shift, and
`BorrowedCoefficients::apply_to` sets the two tables on the caller's
`SpinProperties`.

**How far it was compared with measurements.** The only test available is
to predict one projectile of the crate from another. The table gives, for
each ordered pair, the error (predicted − measured)/measured of the
overturning moment at the target's nodes inside the reference's Mach
range, as mean / root mean square / worst node in percent (number of
nodes), without and with the transfer, and that of the unchanged lift
force. ΔL, Δnose and Δbt are the differences in total, nose and boattail
length and Δ the shift of the centre of gravity, target minus reference,
in calibres. The split at Mach 1.2 is a choice made for reporting.

| Reference → target | ΔL | Δnose | Δbt | Δ | C_Mα unchanged, M ≥ 1.2 | C_Mα transferred, M ≥ 1.2 | C_Mα transferred, M < 1.2 | C_Lα, M ≥ 1.2 | C_Lα, M < 1.2 |
|---|---|---|---|---|---|---|---|---|---|
| **One exterior contour (caliber .50)** | | | | | | | | | |
| Ball M33 → API M8 | 0 | 0 | 0 | −0.01 | +3.3/3.5/+5.2 (3) | +2.5/2.8/+4.3 (3) | +0.7/6.7/−12.1 (5) | −5.6/7.2/−10.4 (3) | +1.9/4.7/+7.2 (4) |
| Ball M33 → APIT M20 | 0 | 0 | 0 | −0.10 | +12.7/12.7/+13.9 (5) | +4.5/4.6/+5.4 (5) | +5.1/5.9/+10.2 (5) | +0.9/11.9/+21.1 (5) | +7.2/8.5/+13.4 (3) |
| API M8 → Ball M33 | 0 | 0 | 0 | +0.01 | −2.8/2.9/−4.4 (4) | −2.0/2.2/−3.5 (4) | +2.2/6.2/+10.4 (3) | +2.0/5.4/+7.3 (4) | +0.1/3.6/−4.8 (3) |
| API M8 → APIT M20 | 0 | 0 | 0 | −0.09 | +9.8/9.9/+11.1 (5) | +2.3/2.9/+3.8 (5) | +7.0/9.5/+15.9 (4) | +2.9/13.8/+26.1 (5) | +3.9/6.2/+9.0 (3) |
| APIT M20 → Ball M33 | 0 | 0 | 0 | +0.10 | −11.1/11.2/−11.9 (3) | −4.6/4.7/−5.1 (3) | −4.8/4.8/−5.1 (3) | −6.3/8.4/−12.7 (3) | −2.6/6.3/−10.7 (3) |
| APIT M20 → API M8 | 0 | 0 | 0 | +0.09 | −9.5/9.5/−9.7 (2) | −3.0/3.1/−3.9 (2) | −6.3/8.4/−14.1 (3) | −5.1/12.8/−16.8 (2) | −2.7/4.2/−6.8 (3) |
| **5.56 mm ball** | | | | | | | | | |
| SS-109 → M855 | −0.02 | −0.05 | −0.05 | −0.04 | +4.5/4.5/+4.5 (1) | −0.1/0.1/−0.1 (1) | +1.7/1.7/+2.0 (2) | +3.2/3.2/+3.2 (1) | −3.5/3.6/−4.6 (2) |
| M855 → SS-109 | +0.02 | +0.05 | +0.05 | +0.04 | −4.8/4.8/−5.2 (3) | −0.4/0.6/−0.8 (3) | −5.2/6.2/−8.6 (2) | −5.4/5.8/−7.5 (2) | +6.3/7.9/+11.0 (2) |
| **7.62 mm match** | | | | | | | | | |
| M118 → 190 Sierra | +0.12 | −0.07 | −0.05 | +0.11 | −7.5/7.5/−9.2 (4) | +2.5/2.5/+3.0 (4) | +1.7/1.7/+1.7 (1) | −2.7/7.4/−14.6 (4) | −8.4/8.4/−8.4 (1) |
| M118 → 168 Sierra | −0.21 | +0.10 | −0.23 | +0.05 | −3.7/3.7/−4.3 (2) | +0.9/1.0/+1.3 (2) | +6.3/6.5/+7.8 (2) | +5.3/8.1/+11.4 (2) | −4.0/4.2/−5.0 (2) |
| 190 Sierra → M118 | −0.12 | +0.07 | +0.05 | −0.11 | +7.7/7.7/+8.0 (2) | −2.7/2.8/−3.2 (2) | −1.4/1.7/−2.3 (2) | −2.9/2.9/−2.9 (1) | +15.1/15.2/+17.3 (2) |
| 190 Sierra → 168 Sierra | −0.33 | +0.17 | −0.18 | −0.06 | +3.7/3.8/+4.2 (2) | −1.7/1.9/−2.5 (2) | +4.5/4.6/+5.6 (3) | +3.6/6.2/+8.6 (2) | +11.8/13.6/+19.1 (3) |
| 168 Sierra → M118 | +0.21 | −0.10 | +0.23 | −0.05 | +4.1/4.2/+5.2 (3) | −1.0/1.1/−1.5 (3) | −5.9/6.1/−7.5 (2) | −3.7/7.6/−10.3 (2) | +5.1/5.8/+8.0 (2) |
| 168 Sierra → 190 Sierra | +0.33 | −0.17 | +0.18 | +0.06 | −4.4/4.5/−5.2 (5) | +1.2/1.7/+2.7 (5) | −5.1/5.1/−5.1 (1) | −6.2/8.0/−12.3 (4) | −3.2/3.2/−3.2 (1) |
| **5.56 mm tracers** | | | | | | | | | |
| L110 → M856 | +0.05 | +0.28 | +0.11 | 0.00 | −10.3/10.3/−10.3 (1) | −10.3/10.3/−10.3 (1) | none | +1.1/1.1/+1.1 (1) | none |
| M856 → L110 | −0.05 | −0.28 | −0.11 | 0.00 | +3.4/6.0/+8.4 (2) | +3.4/6.0/+8.4 (2) | none | −5.1/5.2/−6.2 (2) | none |
| **Different calibre, similar proportions** | | | | | | | | | |
| M118 → Ball M33 | +0.27 | +0.40 | +0.04 | +0.29 | −20.0/20.1/−21.0 (3) | +1.2/2.0/+3.3 (3) | −7.1/8.6/−12.8 (3) | +6.0/7.1/+10.6 (3) | +3.9/4.6/+6.1 (3) |
| Ball M33 → M118 | −0.27 | −0.40 | −0.04 | −0.29 | +26.4/26.4/+27.5 (3) | −0.5/2.0/−2.6 (3) | +7.6/7.8/+9.4 (2) | −10.2/10.2/−10.5 (2) | +1.7/3.0/+4.1 (2) |
| **Not similar** | | | | | | | | | |
| SS-109 → 168 Sierra | −0.09 | −0.50 | +0.06 | −0.11 | −3.1/3.8/−5.5 (3) | −14.4/14.4/−15.4 (3) | −13.1/13.2/−14.6 (2) | +8.1/9.8/+15.2 (3) | +18.6/19.1/+23.9 (3) |
| 168 Sierra → SS-109 | +0.09 | +0.50 | −0.06 | +0.11 | +2.5/2.6/+3.3 (2) | +14.2/14.2/+14.8 (2) | +11.8/11.8/+11.8 (1) | −7.0/7.0/−7.0 (1) | −11.8/11.8/−11.8 (1) |
| SS-109 → L110 | +1.06 | −0.02 | −0.19 | +0.06 | +10.0/10.0/+10.7 (2) | +17.6/17.6/+18.0 (2) | none | −6.4/6.4/−7.4 (2) | none |
| L110 → SS-109 | −1.06 | +0.02 | +0.19 | −0.06 | −10.0/10.0/−10.0 (1) | −17.2/17.2/−17.2 (1) | none | none | none |

**These are measured disagreements between ten projectiles, not an
accuracy of the method.** In plain terms:

- For one contour with different centres of gravity (the three caliber .50
  projectiles, the only test of the exact part), the transfer removes most
  of the difference above Mach 1.2 (root mean square 9.5 to 12.7 % without
  it, 2.9 to 4.7 % with it) and leaves 2 to 5 % of one sign for each pair,
  which these data cannot explain.
- For similar shapes of one calibre (the 5.56 mm ball pair and the three
  7.62 mm match bullets), the transferred C_Mα is within 0.1 to 2.8 % (root
  mean square, worst node 3.2 %) above Mach 1.2, against 3.7 to 7.7 %
  unchanged; below Mach 1.2 it is 1.7 to 6.5 % with a worst node of 8.6 %,
  and the transfer does not always help.
- A nose longer or shorter by half a calibre makes the transferred C_Mα
  wrong by 12 to 15 %, worse than unchanged.
- The lift force differs by 3 to 15 % (root mean square) between similar
  projectiles, with a worst node of 26 %, which is the size of the scatter
  of the measured C_Lα itself.

It is eight pairs of one calibre with one to five nodes in each cell, from
three reports of one author and one range: an indication of size, not a
bound, and not a validation for any other bullet. It supports no threshold
of similarity and no default uncertainty, and the library has neither.
`BorrowedCoefficients::warnings` says when a difference is larger than any
within the three groups of similar projectiles above (the `STUDY_SPAN_…`
constants: 0.33 calibre in total length, 0.17 in nose length, 0.23 in
boattail length, 3.5° in boattail angle, 0.07 calibre in meplat diameter,
1.80 in ogive radius and 0.11 in the shift), when the diameters differ,
when the reference's nodes are not reduced to zero yaw, how many nodes are
single rounds, and the widest gap between nodes. A warning that a
difference is outside those spans says how far the comparison looked; its
absence says nothing about accuracy.

**Nothing is extrapolated.** The borrowed tables exist only where the
reference has both coefficients, and a trajectory that leaves that range
stops with an error. The ranges, and the speeds they correspond to at the
sea-level speed of sound of the library's standard atmosphere (340.294 m/s,
at 15 °C and 101 325 Pa in dry air; the speed for a given Mach number
changes with temperature), rounded inward:

| Reference | Mach range of the borrowed tables | Speed at sea level, 15 °C |
|---|---|---|
| M118 Match | 0.801 to 2.185 | 273 to 743 m/s |
| 190 Grain Sierra Matchking | 0.656 to 2.138 | 224 to 727 m/s |
| 168 Grain Sierra International | 0.753 to 2.210 | 257 to 752 m/s |
| Ball, M33 | 0.551 to 2.653 | 188 to 902 m/s |
| API, M8 | 0.799 to 2.639 | 272 to 898 m/s |
| APIT, M20 (Burnt Tracer) | 0.819 to 2.309 | 279 to 785 m/s |
| Ball, SS-109 | 0.741 to 2.622 | 253 to 892 m/s |
| Ball, M855 | 0.674 to 2.722 | 230 to 926 m/s |
| Tracer, L110 | 1.890 to 2.533 | 644 to 861 m/s |
| Tracer, M856 | 0.758 to 2.570 | 258 to 874 m/s |

A .308 Winchester load at 2600 ft/s (792 m/s, Mach 2.33) is above every
7.62 mm range in this table: the modified point-mass and
six-degree-of-freedom models cannot run it on borrowed tables until the
bullet has slowed into the range, and the library does not extend the
tables.

**Uncertainty.** Four sources can be told apart, and the caller gives the
number for each:

1. the scatter of the reference's nodes
   (`BorrowedCoefficients::node_scatter_uncertainties`, which ties the
   scatter of each lift force node to the part of the transferred moment
   that it changes);
2. the uncertainty of the shift, which contains the error of the caller's
   own centre of gravity (`BorrowedCoefficients::shift_uncertainty`;
   nothing is linearised for a given normal force, because the transfer
   is linear in the shift. Used together with the first source, the
   product of the two errors is in neither term: its variance is
   (σ_N/C_Nα)² of the variance of the shift term, at most 2.4 % with the
   references' own pooled scatter of the lift force);
3. the difference of the two shapes: no constructor and no default. A
   caller who wants a term for it supplies one, with the table above in
   view;
4. what the reference's data lack (single-round nodes, straight lines
   across wide gaps, the yaw bias of the caliber .50 nodes, the drag at
   yaw in C_Nα), for which the library has no term. Three of these have
   a size that follows from the data, for the largest shift of the table
   above (0.11 calibre): the drag due to yaw in C_Nα is up to about 5 %
   of C_Nα (the subsonic nodes of the Ball M855 and the Tracer M856,
   with the yaw drag coefficients their report quotes and the mean
   squared yaw of the rounds), 0.012 in the transferred C_Mα; the drag
   taken as a straight line between lift force nodes is off by up to
   0.075 among the rounds of 6 degrees of yaw or less, at most 0.3 % of
   C_Mα; and the factor cos α_t that the normal
   force leaves out is up to 5.05 % of C_Lα (a single round of the 190 Grain
   Sierra Matchking at a total angle of attack of 18.29 degrees), at
   most 0.3 % of C_Mα.

**How results are marked.** The borrowed tables carry
`CoefficientOrigin::Borrowed` with the reference's printed name, and every
`TrajectoryPoint`, `MonteCarloResult` and `ErrorBudget` computed with them
lists the overturning moment and the lift force as borrowed
(`coefficient_origins`), also after an uncertainty analysis has perturbed
the tables and after serialization. The record says where the tables came
from; it is not a measure of quality. Only these three results carry it.
A zero angle, zero ranges, a lead, a truing fit, a nominal impact and
sensitivities are plain numbers without a record: read
`Shot::coefficient_origins` or `UncertaintyAnalysis::coefficient_origins`
(`coefficientOrigins(shot)` in JavaScript). The normal force table that
the borrowing returns is marked as borrowed too, so an overturning moment
transferred with it for another shift is marked. The tables of
`ReferenceProjectile::coefficient_table`, `normal_force_table` and
`spin_properties` are not marked, because they are that projectile's own
measurements: applying them to a different projectile by hand is borrowing
that the library cannot see, unless the caller marks the tables
(`CoefficientTable::marked_borrowed`). A table that a fit to observed
windages has corrected (see "Truing spin drift") keeps this origin and is
marked as fitted in addition: the record then lists the coefficient both
as borrowed and as fitted.

In JavaScript and TypeScript, `borrowCoefficients(id, own)` returns the
same tables, differences and warnings as plain objects,
`referenceExternalShape` the sketch dimensions, and
`borrowedNodeScatterUncertainties` and `shiftUncertainty` (with the
returned `normalForce` table) the terms of an analysis; spread
`liftForce` and `overturningMoment` into the shot's `spin`. A table's
optional `origin` field carries the mark, and trajectory rows, Monte
Carlo results and error budgets list the marked coefficients in
`coefficientOrigins`.

### Uncertain aerodynamic coefficients

Spin drift from the modified point-mass or six-degree-of-freedom model is
only as good as the coefficient tables behind it, and those are measured
with scatter or estimated with error. The uncertainty analysis
(`openballistics::uncertainty`, experimental) can vary the tables of a
projectile's `SpinProperties` (spin damping, overturning moment, lift
force, pitch damping, Magnus moment, Magnus force, yaw drag, the yaw term
of the overturning moment and the pitch damping force) together with the
scalar inputs, in the Monte Carlo analysis, the sensitivities and the
error budget. The zero-yaw drag is not one of them: its uncertainty is the
ballistic-coefficient scale.

The uncertainty of a table is a sum of independent terms
(`CoefficientUncertainties`). Each term is

- relative (a fraction of the coefficient) or absolute (coefficient
  units);
- a constant, or a profile of values at Mach-number knots, interpolated
  linearly and never extrapolated: a profile that does not cover every
  node of the table it is applied to is an error;
- `Full` across Mach number (one random deviate moves the whole curve: a
  systematic error of an estimate) or `Independent` (one deviate per knot:
  the scatter of separately measured values);
- normal (the profile is one standard deviation) or uniform on an interval
  (a bound, which may be one-sided; the caller owns that choice).

A term can be shared by several coefficients, which then move together.
The perturbation is applied to the node values of the table, which keeps
its Mach numbers and interpolation.

```rust
use openballistics::stability::CoefficientKind;
use openballistics::uncertainty::{CoefficientUncertainties, CoefficientUncertainty};

// 5 % (one standard deviation) common to the lift force and overturning
// moment, and 10 % on the spin damping, each for the whole curve.
let terms = CoefficientUncertainties::new()
    .with_shared(&[
        (CoefficientKind::LiftForce, CoefficientUncertainty::relative(0.05)),
        (CoefficientKind::OverturningMoment, CoefficientUncertainty::relative(0.05)),
    ])
    .with(CoefficientKind::SpinDamping, CoefficientUncertainty::relative(0.10));
// analysis.with_coefficient_uncertainties(terms)
```

**The correlation across Mach number must follow from what the quoted
figure is.** The same figure used as `Full` and as `Independent` gives
results that differ by a factor of about √n for n knots that matter to the
flight. Likewise, in the modified point-mass model with the classical yaw
of repose and no yaw-dependent table (no yaw drag and no yaw term of the
overturning moment), the path depends on the lift force and overturning
moment coefficients only through their ratio: a common relative error of
both then changes nothing, so errors of the two from one source belong in
one shared term, and independent terms would show a spread that is not
there. That holds for this form only. With the Lieske–Reiter or Bradley
yaw of repose and a Magnus force or Magnus moment table (which enter
those forms beside the overturning moment), with a yaw-dependent table,
or in the six-degree-of-freedom model, the path does not depend on the
ratio alone, and a common factor changes it. Even where the path is
unchanged, a common factor changes the overturning moment coefficient and
with it the gyroscopic stability factor, hence which samples the model
rejects and which are flagged.

Sources of figures the library offers, each with its assumptions in its
documentation:

- `estimation::spin73::pitch_damping_uncertainty` and
  `magnus_moment_uncertainty` turn the probable errors the SPIN-73 report
  states into standard deviations (`statistics::standard_deviation_from_probable_error`,
  the probable error divided by the upper quartile of the standard normal
  distribution, 0.6745). The report states the probable errors only; the
  normal distribution, and whether the error is `Full` or `Independent`
  across Mach number (the caller chooses), are assumptions. The probable
  errors are statistics of the report's fits, with the number of data
  points its Table 1 gives for each (63 or 78 for the damping moment, 59
  or 72 for the Magnus moment); the report does not state the calibres of
  those data. Its sample cases are projectiles of 20 mm to 175 mm.
- `openballistics-data`: `ReferenceProjectile::repeat_shot_scatter` pools
  the scatter of the repeat shots of a measured coefficient about the
  means of their nodes and reports its degrees of freedom, which are few
  (1 to 10): with 3 degrees of freedom the true standard deviation lies
  between 0.57 and 3.7 times the estimate at 95 % confidence.
  `node_scatter_uncertainty` turns a per-round standard deviation of the
  caller's choice into an `Independent` term at the table's own nodes,
  each divided by the square root of the node's number of rounds.

No source of an uncertainty for the spin damping, lift force or Magnus
force of an estimate is offered: the caller supplies those figures.

**What the band is not.** It is the spread of the model's output under
the uncertainties given. It contains no error of the model itself (the
modified point-mass model's neglect of transient yaw, the linear
aerodynamics, the interpolation between nodes), no error of an estimate
outside the cases its statistics were drawn from, and nothing for an input
left without an uncertainty.

A sample is rejected only when the solver itself rejects it (for example a
gyroscopically unstable sample in the modified point-mass model, or a
perturbed table that is not finite). By default (`FailedSamples::Abort`)
the first such sample ends the analysis with its error. With
`FailedSamples::Count` the failures are recorded with their sample numbers
and causes, counted as not hits, and left out of the mean, covariance and
percentiles, which then describe the successful samples only;
`MonteCarloResult::failure_fraction` gives their fraction with a
confidence interval. The reported hit probability is then the fraction of
all samples that were computed and hit, an estimate of the probability
that a shot is computed and hits.

The two settings differ in what they compute at the centre (every input
at its mean). Under `Count` the impact at the centre is computed first and
its failure ends the analysis. Under `Abort` a Monte Carlo analysis
computes the samples only, so a configuration that fails at its centre
but for none of the samples drawn returns a result. The nominal impact,
the sensitivities and the error budget always evaluate the centre.

With coefficient terms, the result also lists the samples that ran
although a stability criterion of the linear theory fails
(`stability_flags`). The criteria use the zero-yaw coefficients at the
muzzle and at the target only: an instability that occurs only between
the two is not flagged. A criterion that cannot be formed is reported as
not evaluated, not as passed: `gyroscopically_unstable_samples` and
`dynamically_unstable_samples` are `None` (absent in JavaScript) then, and
the dynamic criterion needs pitch damping and Magnus moment tables, which
measured data often lack. The modified point-mass model itself rejects a
gyroscopic stability factor of 1 or less, so there such a sample is a
failure and the gyroscopic count is zero by construction (or not
evaluated); only the point-mass and six-degree-of-freedom models can
give a positive one. A flag reports the linear criterion, not a failed
trajectory, and a bullet can fail it in every sample and still fly: in
McCoy's example of the .308 in, 168 grain match bullet (*Modern Exterior
Ballistics*, §10.11) the gyroscopic stability factor is 1.70 where the
dynamic stability factor of 0.1147 asks for more than 4.6, and the slow
mode of its six-degree-of-freedom trajectory grows to a limit cycle that
McCoy attributes to the nonlinear Magnus moment (§9.5, Example 9.1).

Sensitivities to a coefficient term are the change of the impact per
standard deviation of the term's random deviate (1 for a normal deviate,
(high − low)/√12 for a uniform one), one row per term (`Full`) or per
knot (`Independent`); the error budget has one row per term. Every
sensitivity carries an indication of the error of its central difference.

### Truing spin drift

`Truing::with_lift_moment_correction` (experimental) fits one correction
of the aerodynamic coefficients behind the spin drift to observed
windages. It is worth knowing how little such observations say before
using it.

**What windage determines.** In the modified point-mass model the
sideways acceleration of the yaw of repose is, to first order,
proportional to (I_x p / (m d)) · C_Lα / C_Mα along the flight (axial
moment of inertia, spin, mass, diameter, and the lift force and
overturning moment coefficients; McCoy, *Modern Exterior Ballistics*,
(9.57) and (9.59)). Windages determine one factor on that combination and
nothing finer. They cannot tell an error of C_Lα from an error of C_Mα,
of the position of the centre of gravity (which moves C_Mα), of the axial
moment of inertia, of the twist rate or of the spin damping. A factor
common to both tables changes no trajectory with the classical yaw of
repose (for a projectile without a yaw drag table and without a yaw term
of the overturning moment, which read the size of the yaw of repose).
With the other two forms it changes the drift a little, through the
Magnus terms, which are divided by the overturning moment: for the
bullet of the example below a common factor of 1.10 raises the drift by
2.2 to 3.0 parts in 10⁴ with the Lieske–Reiter form and by 0.7 to 1.0
parts in 10⁴ with Bradley's, between 100 m and 800 m. That is far below
any measurement, so the common factor stays undetermined.

**The carrier is your choice.** The fit therefore offers one correction,
on one table that you name: `LiftMomentCorrection::LiftForceScale` (a
factor on the lift force table), `OverturningMomentScale` (a factor on
the overturning moment table) or `CenterOfGravityShift { normal_force }`
(C_Mα + Δ C_Nα with a fitted shift Δ in calibres, the same transfer as
`transfer_moment_coefficient`). Two cannot be selected together. All
three fit the same windages equally well as long as the corrected
projectile stays gyroscopically stable: a drift smaller than the model's
needs a larger overturning moment coefficient, which lowers the
stability factor S_g in the same proportion, so the two carriers on the
overturning moment cannot carry a drift below the fraction 1/S_g of the
model's. The lift force coefficient does not enter S_g. A factor k on it can
make the drift smaller without limit, and larger only up to a point: the
sideways term of the yaw of repose goes as k h_L/(1 + k² h_L²) (h_L is
of the order of 0.01 for a rifle bullet), which is proportional to k
only while k h_L is small and is largest at k h_L = 1, some tens of
times the model's drift. Which table carries the
correction is your statement of what is believed to be in error, not an
identified cause, and it decides what the corrected projectile predicts
where one table is read alone (the gyroscopic stability factor, for
example). The yaw term of the overturning moment, a table of its own,
is neither scaled nor shifted. The cant, the twist, the moments of inertia, the spin damping
and the Magnus coefficients are taken as given and not fitted: their
errors go into the fitted number. A corrected table reproduces the
observed drift better; it is not for that reason a better coefficient.

**How weak the data are.** The numbers below are computed by the
`trued_spin_drift` example for an illustrative .308 inch, 175 grain
bullet at 2300 ft/s from a 12 inch twist with borrowed coefficients, in
the standard atmosphere, with the Lieske–Reiter yaw of repose; they are
that example's, not general constants.

| At 800 m | |
|---|---|
| Spin drift in still air, without earth rotation | 167 mm |
| Deflection by a uniform crosswind of 1 m/s | 500 mm: the whole drift equals a crosswind of 0.33 m/s |
| Horizontal Coriolis deflection at latitude 45°, firing north | 60 mm, 36 % of the drift |
| One degree of cant with the sights set for 800 m | 183 mm |

| Eight windages, 100 to 800 m, each good to 20 mm | Standard error of the factor |
|---|---|
| Crosswind and zero known exactly | 8.7 % |
| Crosswind known exactly, zero offset fitted | 28 % |
| Mean crosswind known to 0.2 m/s, zero known exactly | 61 % |
| Mean crosswind known to 0.2 m/s, zero offset fitted | 64 % |

The wind's share hardly shrinks with more ranges in one string (61.0 %
from the windage at 800 m alone, 60.8 % from all eight): the error of
the wind is common to the string, and only strings fired in independent
wind average it down.
`Truing::expected_precision` (`expectedTruingPrecision` in JavaScript)
computes such numbers for your own shot, distances and uncertainties
before a shot is fired: it reads the kinds, distances and uncertainties
of the observations and ignores their values.

**What the fit does about the rest.**

- *Crosswind.* A crosswind is never fitted freely. With
  `with_crosswind_uncertainty(configuration, σ_w)` a uniform crosswind is
  fitted for that configuration together with the observation "0 ± σ_w";
  this is generalised least squares with an error common to the windages
  of the string. Without it the wind of the shot is taken as exact and the
  reported standard errors contain no wind error at all. A wind that
  varies along the range is not represented.
- *Windage zero.* `with_windage_offset(true)` fits one angle shared by
  all configurations, added to the windage angle of each shot. It is
  told from the drift only by the curvature over a span of distances, at
  the cost shown above. Without it the zero is taken as exact, and one
  windage alone is then accepted: it determines one factor with no
  degree of freedom left, so nothing in the result can reveal a misfit.
- *Earth rotation.* Required on every shot of the fit
  (`Shot::with_earth_rotation`), unless
  `with_earth_rotation_required(false)` says that the data do not contain
  the deflection.
- *Muzzle velocity and drag* can be fitted in the same fit from heights,
  velocities or times of flight; the windage then uses the fitted flight.

**What is refused.** The fit returns `ParametersNotIdentifiable`, and no
flagged result, in four cases, each with its own reason in the error:

- the confidence interval of the correction reaches a coefficient of
  zero: the data do not establish the sign of the effect at the stated
  level;
- least squares asks for a drift of the sign opposite to the model's, or
  for none, after any fitted zero offset and crosswind. With a factor on
  the lift force the estimate is then at or beyond a coefficient of
  zero; with a correction of the overturning moment it is at the limit
  of gyroscopic stability. Mirrored windages end here with any carrier,
  and the reason says to check the hand of the twist and the sign of
  windage (positive to the right). Windages
  whose uncertainty is comparable to the drift itself can end here too,
  by chance, although the model without a correction fits them; the
  reason says so, and states only where the estimate is. A correction
  of the overturning moment that arrives where a value of the corrected
  table is zero, and a correction that grows beyond any bound, have
  reasons of their own that state just that. A reason is given only
  when the estimate has itself arrived at an end of its domain or when a
  difference step of the Jacobian about the estimate makes the
  projectile unstable (the commonest case); a fit that merely reaches
  the iteration limit, as it can with a limit below the default, or from
  whose estimate no step can be taken, returns `FitNotConverged`;
- a correction of the overturning moment makes the projectile
  gyroscopically unstable (a drift below 1/S_g of the model's, for
  example). The observations may determine the factor well; it is the
  carrier that cannot hold it. The reason states what holds at the step
  that stops the fit: the projectile is unstable with the correction and
  stable with the correction at its neutral value and the other fitted
  parameters as they are. It adds that the lift force coefficient does
  not enter the stability factor, which is a fact about S_g and
  not a statement that a fit with that carrier succeeds: when other
  parameters are fitted too (a muzzle velocity, say), such a fit can
  still meet the stability limit through them. A projectile that is
  unstable without the correction as well is reported as
  `GyroscopicallyUnstable`, whatever carries the correction;
- as for every fit, parameters that cannot be told apart, such as a
  correction and a zero offset from windages at one distance.

A shift of the centre of gravity must leave every value of the
overturning moment table with its sign, over the whole table and not only
where the shots fly. When the shift that the observations ask for, or an
end of its confidence interval, is stopped by a value at a Mach number
outside those, at the muzzle and at the observation distances, of the
shots that use that table, the fit is refused with `CorrectionLimitedByTable`, which
gives that Mach number and says whether the estimate or its interval
reached it. A scale factor has no condition on values of its table that
are not flown. A shift driven toward a zero of a value that is flown is
refused as well: with the reason of a value at zero if the estimate
arrives there, or as `FitNotConverged` if the iteration limit comes first.
Windages larger than a factor on the lift force table can reach give a
result with a very large χ² or `FitNotConverged`.

There is no prior on the correction.

**The corrected projectile.** `TruingResult::corrected_spin_properties`
returns the spin properties with the corrected table, which keeps its
origin and gains a second mark: a borrowed table is still borrowed, an
estimated one still estimated, and `is_fitted()` is true in addition.
(`LiftMomentCorrection::applied_to` does the same for a value that you
hold, and returns an error for a value outside the domain of the
correction: a factor that is not positive, or a shift that takes the
overturning moment to zero or through it.)
Every `TrajectoryPoint`, `MonteCarloResult` and `ErrorBudget` computed
with it lists the coefficient under `coefficient_origins.fitted()`.
`TruingResult::coefficient_uncertainties` gives the fit's uncertainty of
the correction as a term of an uncertainty analysis, in place of a term
you had for how well the whole table fits the projectile. An error common
to both tables does not move the drift and is not determined; keep it as
a term shared by the two. The correction is one number for the whole
table, although the windages probe only the Mach numbers flown, and
nothing is extended beyond the Mach range of the tables.

```rust
use openballistics::truing::{LiftMomentCorrection, Truing};
use openballistics::units::Velocity;

// One correction, carried by the lift force table; a windage zero offset
// shared by all configurations; the mean crosswind of the first
// configuration known to 0.2 m/s.
let truing = Truing::new()
    .with_lift_moment_correction(LiftMomentCorrection::LiftForceScale)
    .with_windage_offset(true)
    .with_crosswind_uncertainty(0, Velocity::from_meters_per_second(0.2));
// truing.expected_precision(&configurations)?   what the design can give
// truing.fit(&configurations)?                  the fit, or a refusal
// fit.lift_force_scale()                        the factor with its interval
// fit.corrected_spin_properties(&spin)?         the table, marked as fitted
// fit.coefficient_uncertainties()?              its uncertainty, for an analysis
```

The `trued_spin_drift` example is the complete program, with synthetic
observations.

### Atmosphere

The atmosphere supplies air density and speed of sound at each altitude.
`StandardAtmosphere` implements the U.S. Standard Atmosphere, 1976 from its
defining layer equations, valid from −5 km to 80 km. `SiteAtmosphere`
takes measured conditions at the firing site and computes moist-air density
with the CIPM-2007 equation (Picard et al., *Metrologia* 45, 2008), with
temperature falling at the standard 6.5 K/km above the site and pressure from
the hydrostatic equation. The CIPM-2007 equation is validated for 15–27 °C
and 600–1100 hPa; outside that range the result is an extrapolation, which
`within_formula_range` reports. Army Standard Metro follows McCoy, Ch. 8, §8.5, anchored at the firing site's
altitude, temperature and pressure; it assumes the standard 78 % relative
humidity of that atmosphere.

### Solver

The point-mass model integrates McCoy's equations (8.1)–(8.6) with time as
the independent variable. The model uses a flat earth: gravity acts along
the vertical at the muzzle and earth curvature is not included, except in
the height at which normal gravity and the atmosphere are evaluated when
normal gravity is set. The Coriolis acceleration −2 Ω × V of the rotating
earth (McCoy (8.27)) is added when a shot is given its latitude and the
azimuth of its line of sight.

### Gravity

By default the magnitude of gravity is constant (standard gravity unless
set). `Shot::with_normal_gravity` uses instead the normal gravity of the
WGS 84 ellipsoid (NIMA TR8350.2, 3rd ed. with Amendment 1, Ch. 4), the
gravity of the rotating level ellipsoid including the centrifugal
acceleration, evaluated at the projectile's true position at every step
from the closed expressions of the report. It takes the geodetic latitude
and the height above the ellipsoid (as a GNSS receiver reports it, not the
altitude above mean sea level) of the muzzle and the azimuth of fire. The
direction of gravity stays along the vertical at the muzzle. With normal
gravity the atmosphere is evaluated at the projectile's true height: the
muzzle altitude plus its change in height above the ellipsoid, which
includes the earth's curvature (about 0.31 m at 2 km).

### Spin, stability and aerodynamic jump

A projectile may carry `SpinProperties`: mass, diameter, axial and
transverse moments of inertia, rifling twist and Mach-dependent tables of
the spin damping, overturning moment, lift force, pitch damping and Magnus
moment coefficients. The spin rate starts at 2π V₀ per twist length and
decays by the spin damping moment along the path (McCoy, Ch. 10, (10.39)).
Each trajectory point then reports the gyroscopic stability factor
S_g = P²/(4M) and the dynamic stability factor S_d = 2T/H of the linearized
theory of yawing motion (McCoy (10.85), (10.107)). In the point-mass model
these are outputs: the yaw itself does not act on the path.

Every coefficient table records where its numbers come from
(`CoefficientTable::origin`, experimental): the caller's own
(`CoefficientOrigin::Given`), an estimate of one of this library's
estimators (`Estimated`, with the method), or measurements of another
projectile (`Borrowed`, with its name). The record goes with the table into
`SpinProperties`, through serialization and through the perturbations of an
uncertainty analysis. Every trajectory point, Monte Carlo result and error
budget lists the coefficients whose table is borrowed and those whose table
is estimated (`coefficient_origins`), so a number computed from such tables
can be told from one computed from the caller's own. No other result
carries the record: for a zero, a lead, a truing fit, a nominal impact or
sensitivities, read `Shot::coefficient_origins` or
`UncertaintyAnalysis::coefficient_origins`. It lists every such
table the projectile holds, whether or not the model in use reads it. A
table built again from the points of a marked table counts as the caller's
own.

### Miller's stability rule (empirical)

`empirical::MillerStability` (experimental) estimates the gyroscopic
stability factor at the muzzle from four numbers a shooter can measure:
the bullet's mass, diameter and length, and the rifling twist. It is Don
Miller's twist rule (D. Miller, "A New Rule for Estimating Rifling Twist",
*Precision Shooting*, March 2005, pp. 43–48, and "How Good Are Simple
Rules For Estimating Rifling Twist", *Precision Shooting*, June 2009,
pp. 48–52). With the mass m in grains, the diameter d in inches, and the
length l and the twist t in calibres,

s = 30 m / (t² d³ l (1 + l²)) · (v / 2800 ft/s)^(1/3) · ρ_std / ρ.

**This is an empirical fit, not a physical model.** The constant 30 comes
from correlations of the moments of inertia and of the overturning moment
coefficient over measured bullets, at 2800 ft/s and at the air density of
the Army Standard Metro atmosphere, 0.075126 lb/ft³; those are the
defaults. Nothing else in the library calls it. Where a projectile has
`SpinProperties` with an overturning moment table, the stability factor
reported along its trajectory is the physical result and the one to use.

- `with_muzzle_velocity` applies the velocity correction, which its author
  calls very crude; below 1120 ft/s the value for 1120 ft/s is used.
- `with_air_density` applies the air correction with the density you give
  (for example from one of this library's atmospheres).
- `with_metal_length` uses the form for plastic-tipped bullets
  (M. W. Courtney and D. G. Miller, "A Stability Formula for Plastic-Tipped
  Bullets", arXiv:1410.5340 and arXiv:1410.5737): (1 + l²) becomes
  (1 + l_m²), with l_m the length of the metal part.
- `stability_factor` returns the estimate; `twist_for` returns the twist
  that gives a chosen stability factor, in the direction of the twist
  given.

Stated accuracy: over 40 measured cases of 14 bullets, the estimated twist
differs from the actual one with a standard deviation of 2.8 % (Miller
2009, Table IV), and 95 % of the cases are within 5.2 % (p. 51); the
percentage error of a stability factor computed from a twist is about
double. Those cases span lengths of 3.14 to 5.48 calibres and velocities
of 1120 to 3696 ft/s, ends included; outside them the estimate is still
given, with a flag (`length_outside_tested_range`,
`velocity_outside_tested_range`). The rule is for solid and solid-core
bullets. Its author reports anecdotal evidence that plastic-tipped and
hollow-base bullets may have larger errors, and that above 3600 ft/s the
velocity correction may call for a faster twist than needed (Miller 2009,
p. 52). The original form underestimates the stability of plastic-tipped
and open-tip match bullets, and both forms underestimate it for a core
much less dense than the jacket. The plastic-tip form was tested on three
bullets, two of them by tumbling alone. Courtney and Miller print the air correction with a reference
pressure of 29.92 in Hg where Miller's is 750 mm Hg, a difference of
1.33 % in the stability factor; Miller's reference is used for both forms.

```rust
use openballistics::empirical::MillerStability;
use openballistics::stability::Twist;
use openballistics::units::{Length, Mass, Velocity};

fn main() -> Result<(), openballistics::Error> {
    // A 168 gr, .308 bullet 1.226 in long in a 12 in twist at 2600 ft/s.
    let rule = MillerStability::new(
        Mass::from_grains(168.0),
        Length::from_inches(0.308),
        Length::from_inches(1.226),
        Twist::right_hand(Length::from_inches(12.0))?,
    )?
    .with_muzzle_velocity(Velocity::from_feet_per_second(2600.0))?;
    let estimate = rule.stability_factor()?;
    println!("stability factor {:.2}", estimate.value());
    // The twist for a stability factor of 2 in the same conditions.
    let twist = rule.twist_for(2.0)?.twist();
    println!("twist for 2.0: {:.1} in", twist.length().inches());
    Ok(())
}
```

In JavaScript, `millerStabilityFactor(rule)` and
`millerTwistFor(rule, stabilityFactor)` take the same inputs as a plain
object in SI units and return the estimate with its flags
(`lengthOutsideTestedRange`, `velocityOutsideTestedRange`,
`plasticTipForm`); `MILLER_REFERENCE_MUZZLE_VELOCITY` and
`MILLER_REFERENCE_AIR_DENSITY` are the defaults. Both are experimental.

```ts
import { init, millerStabilityFactor, millerTwistFor, units } from "openballistics";

await init();
const rule = {
  mass: units.fromGrains(168),
  diameter: units.fromInches(0.308),
  length: units.fromInches(1.226),
  twist: { length: units.fromInches(12), direction: "right" as const },
  muzzleVelocity: units.fromFeetPerSecond(2600),
};
console.log(millerStabilityFactor(rule).value);
console.log(units.toInches(millerTwistFor(rule, 2.0).twist.length));
```

### Modified point-mass model

`Shot::with_model(Model::ModifiedPointMass { yaw_of_repose })` selects the
modified point-mass model of McCoy, Ch. 9, §9.7. The projectile's axis is
taken to lie at its yaw of repose, the quasi-steady angle at which the
overturning moment balances the gyroscopic response to the turning of the
flight path, and the lift, Magnus force and yaw drag at that angle are added
to the point-mass equations (McCoy (9.59)); the spin rate is integrated as
above. Spin drift is the windage this produces. The yaw of repose comes from
McCoy's (9.56) (with the Magnus force and moment, the default), the
classical (9.57), or Bradley's closed form (9.61), solved together with the
equations of motion. The model neglects the transient yawing motion, so it
does not hold where that motion is large (for example near the summit of a
very high-angle trajectory), it needs a gyroscopically stable
projectile, and it assumes a small yaw of repose: above a limit (default
5°, settable with `Shot::with_yaw_of_repose_limit`) it returns an error. It needs `SpinProperties` with spin damping, lift force and
overturning moment tables, plus the Magnus force coefficient (and, for the
default formula, the Magnus moment).

The aerodynamic jump due to a crosswind (or vertical wind) at the muzzle is
McCoy's linear-theory result (12.93), J = −k_x² (C_Lα/C_Mα)(2π/n)(W_z/V₀)
for a crosswind; when switched on it turns the launch direction. The lag
drift of a crosswind is already part of the point-mass trajectory.

### Six-degree-of-freedom model

With the `six-dof` feature,
`Shot::with_model(Model::SixDegreesOfFreedom(SixDofLaunch::default()))`
selects the rigid-body model of McCoy, Ch. 9, §9.1–9.3. The state adds the
unit vector along the projectile's axis and its angular momentum, so the
yawing motion itself is computed: the fast and slow epicyclic modes after a
tip-off at the muzzle (`SixDofLaunch` sets the initial pitch, yaw and
transverse angular velocities in McCoy's conventions), their damping, the
settling to the yaw of repose and nonlinear coning when the Magnus moment
depends on the yaw. It needs `SpinProperties` with every coefficient of the
model: spin damping, lift force, Magnus force, pitch damping force
(`with_pitch_damping_force`; a table of zeros if it is to be neglected),
yaw drag, overturning moment and its yaw term, pitch damping moment and
Magnus moment; a table of zeros neglects a term explicitly, none is assumed
zero. A fixed integration step must resolve the fast yawing motion (at
least 50 steps per cycle, checked at the muzzle). It is a research tool: it
takes many more integration steps than the other models, and with the
earth's rotation it uses the exact rotating-frame form of the equations.

### Shot geometry

Ranges in a trajectory table are distances along the line of sight, which
may be inclined. Heights above the line of sight are measured normal to it,
and windage is horizontal. The bore elevation and windage are angles from
the line of sight in the rifle's own frame, so they turn with the cant.
`Shot::zero` finds them for a given zero distance.

### JavaScript and TypeScript API

Call `init()` once and await it; it loads the WebAssembly module (from the
package's own files in Node, by `fetch` elsewhere, or from a URL or bytes
you pass). Inputs and results are plain objects: a shot describes the
projectile, atmosphere, wind, sight geometry and integrator, and
`trajectory`, `zero`, `zeroRanges`, `lead`, `airAt`, `dragCoefficient`, `ownDragCoefficient`, `estimateDrag`,
`estimatedDragTable`, `unverifiedMachBand`,
`massProperties`, `profileFromGeometry`, `radiusAt`, `radiusAheadOf`,
`estimateSpin73`, `spin73CoefficientTable`,
`estimateMoore72`, `moore72CoefficientsAt`, `moore72CoefficientTable`,
`convertBallisticCoefficient`, `muzzleVelocityAt`, `linearStability`,
`linearStabilityFromParameters`, `aerodynamicJump`,
`millerStabilityFactor`, `millerTwistFor`, `fitTruing`,
`expectedTruingPrecision`, `correctedSpinProperties`,
`truedCoefficientUncertainties`,
`ballisticCoefficientFromVelocities`, `monteCarlo`, `sensitivities`,
`errorBudget`, `nominalImpact`, `standardDeviationFromProbableError`,
`spin73PitchDampingUncertainty`, `spin73MagnusMomentUncertainty`,
`referenceRepeatShotScatter`, `referenceNodeScatterUncertainty`,
`coefficientOrigins`, `boattailAngle`, `normalForceTable`, `transferMomentCoefficient`,
`shiftUncertainty`, `referenceExternalShape`, `borrowCoefficients` and
`borrowedNodeScatterUncertainties` mirror the Rust functions. A
coefficient table may carry an `origin` (absent for your own numbers), and
every trajectory point, Monte Carlo result and error budget lists the
coefficients whose table is borrowed or estimated in `coefficientOrigins`
(and, under `fitted`, those whose table a fit has corrected; the three
lists are always present, and a fitted table carries `fitted: true`). An analysis takes its uncertain coefficient tables as
`coefficientUncertainties` and its treatment of failed samples as
`failedSamples`. `monteCarlo`
takes a numeric seed for its ChaCha20 generator. The reference projectile
data are part of the package: `referenceProjectiles` lists the projectiles,
`referenceData` returns everything held for one (report, physical
characteristics, rounds as printed with a `status` for every cell and
`null` where a report gives nothing, notes, measured nodes), and
`referenceSpinProperties` returns its spin properties for a twist, ready
to spread into a shot's `spin` together with the tables you supply. Errors are thrown as `OpenBallisticsError` subclasses
(`InvalidInputError`, `OutOfRangeError`, `ConvergenceError`,
`TrajectoryError`, `NotAvailableError`) with a stable `kind` and the error's fields in `details`.
Unknown or misspelled fields in an input object are rejected.

## Examples

See [`crates/openballistics/examples`](crates/openballistics/examples). Run
one with:

```sh
cargo run --example pistol_trajectory
cargo run --example truing
cargo run --example hit_probability
cargo run --example drag_estimate
cargo run --example mass_properties
cargo run --example spin73_coefficients
cargo run --example moore72_coefficients
cargo run --example miller_stability
cargo run -p openballistics-data --example reference_data
cargo run -p openballistics-data --example spin_drift_band
cargo run -p openballistics-data --example borrowed_coefficients
cargo run -p openballistics-data --example trued_spin_drift
```

TypeScript examples are in [`examples/typescript`](examples/typescript),
after building the package:

```sh
node examples/typescript/quick-start.ts
node examples/typescript/spin-drift-band.ts
node examples/typescript/moore72-coefficients.ts
node examples/typescript/borrowed-coefficients.ts
node examples/typescript/trued-spin-drift.ts
node examples/typescript/miller-stability.ts
npm run check-bundle --workspace openballistics-examples
```

`borrowed_coefficients` (in Rust and, as `borrowed-coefficients`, in
TypeScript) borrows the coefficients of the closest 7.62 mm reference for an illustrative .308 bullet and prints the differences, the
warnings, the record on the results and a spin drift band.
`spin-drift-band` (in Rust and in TypeScript) gives the spin drift of a
measured bullet as a band, with the share of each coefficient's
uncertainty, and says where each figure comes from.
`trued_spin_drift` (in Rust and, as `trued-spin-drift`, in TypeScript)
fits a correction of the lift-to-moment ratio of that illustrative bullet
to synthetic windages: it prints what the windage at 800 m is made of,
what a factor common to both tables does to the drift, the precision that a set of observations can give, a fit that is refused
and why, a fit with its intervals, and the band of the windage before and
after. `miller_stability` (in Rust and, as `miller-stability`, in
TypeScript) prints the stability factors and twists that Miller's
empirical rule estimates for three bullets, with the flags on estimates
outside the cases the rule was tested on. The last command bundles `browser.ts` for the browser with esbuild,
emitting the WebAssembly file as an asset, and checks that the bundle runs;
serve `examples/typescript` and open `browser.html` to run it in a browser.

## Accuracy and validation

- Closed-form checks: the vacuum trajectory, straight-line flight with drag
  and no gravity (with and without wind, and across ballistic-coefficient
  bands), each to 1e-10 relative or better at tight tolerance.
- Shot geometry, zeroing and lead are checked against vacuum closed forms
  (inclined line of sight, cant, sight offsets, zero angles, near and far
  zeros, lead), and inclined fire against McCoy's Example 3.5 (Ch. 3).
  Range-segmented and height-varying wind are checked against closed forms
  for straight-line flight with drag.
- Worked examples from McCoy, Ch. 8 (Figs. 8.3, 8.5, 8.6) are reproduced to
  the precision of the printed values.
- Normal gravity is checked against the printed constants of the WGS 84
  report (equatorial and polar gravity, the derived ellipsoid constants),
  its Somigliana formula on the ellipsoid, its Taylor series near the
  surface and its exact route through the spherical components; along a
  trajectory, against a first-order perturbation solution in a vacuum.
- Earth rotation is checked against the exact vacuum solution in the
  rotating frame and against McCoy's flat-fire Coriolis results (Ch. 8,
  §8.8), with the difference from the flat-fire approximation derived and
  checked. Spin decay is checked against the closed form for constant
  coefficients (McCoy (10.78)); the stability factors and epicyclic modes
  reproduce McCoy's §10.11 example and Tables 10.2 and 10.3, and the
  aerodynamic jump his crosswind example (Ch. 12).
- The modified point-mass model reproduces the spin drift of McCoy's
  Example 9.1 (Ch. 9) for three twist rates to within 0.2 in at 1000 yd,
  and the size and direction of the yaw of repose he reports. It reduces
  exactly to the point-mass model when the lift and Magnus force vanish and
  no yaw-drag table is given,
  mirrors for a left-hand twist, and its three yaw-of-repose formulas agree
  where theory says they must.
- The six-degree-of-freedom model conserves angular momentum, spin and
  rotational energy in a vacuum and follows the closed-form torque-free
  precession and the vacuum parabola to 1e-9; it reduces to the point-mass
  model when the attitude exerts no force; it agrees with the modified
  point-mass model's spin drift within 0.15 in at 1000 yd; and it reproduces
  McCoy's Example 9.1 with a tip-off (first maximum yaw, coning amplitude and
  rate at three ranges, stability factor and the 1000 yd zero) to the
  printed precision, and an independent implementation of the same
  equations to a few hundredths of a degree and inch.
- The default integrator tolerance is tested against a much tighter reference
  and shown to keep integration error more than 100 times below the effect of
  a 1 ft/s change in muzzle velocity.
- Truing recovers known parameters from noise-free synthetic data to
  1e-8 relative, and over 400 seeded noisy datasets its 95 % confidence
  intervals cover the truth at a rate inside the exact binomial 99.9 %
  acceptance band. The truing of the lift-to-moment ratio is checked
  against a closed form for the spin drift in flat fire with constant
  coefficients (which the model's windage matches to within the stated
  second-order terms, a few parts in 10⁴), against windages computed by an
  independent integration of the same equations (the factor behind them
  is returned to 10⁻⁸), by the statement that a common factor on both
  tables changes no trajectory with the classical yaw of repose, and by
  the coverage of its intervals over seeded noisy data sets with an
  uncertain crosswind and a zero offset. The drift printed for three
  twists in McCoy's Example 9.1 asks for no correction of the book's
  coefficients (a factor within 2 % of one); this is a weak check, since
  the printed values resolve about 1 % and come from a different model
  tier. Monte Carlo moments and hit probabilities match exact
  values from independent quadrature (vacuum and straight-line cases)
  within their statistical error; the statistical functions are checked
  against closed forms and numerical integration.
- Uncertain coefficient tables are checked against closed forms of the
  modified point-mass model without drag (McCoy, *Modern Exterior
  Ballistics*, (9.56)–(9.61)): the drift as a function of the ratio of the
  lift force to the overturning moment, its exact invariance under a
  factor common to both, the offsets from the spin damping and the Magnus
  moment, and the variance of a term independent between two knots. The
  sensitivities match the analytic derivatives within the stated accuracy
  of each closed form (a few parts in 10⁶ for the lift and overturning
  moment scales), and Monte Carlo moments match the exact moments within tolerances whose
  probability of failing by chance is below 10⁻⁶. An analysis without
  coefficient terms gives bit-for-bit the results it gave before they
  existed, and failed samples do not shift the random numbers of the
  others.
- The drag estimator reproduces every printed column of the three sample
  outputs of ARBRL-TR-02293 (Figs. 26–28) to the printed three decimals,
  except two points of one example that fall in the excluded band above
  Mach 1.
- Mass properties from geometry are checked against closed forms
  (cylinder, cone, frustum, sphere, spherical segment, tubes, nested
  cylinders and spheres within spheres) and, for ogive bodies with and
  without a core and a polymer tip and for arcs of radius up to 4e11
  calibres, against the defining integrals evaluated independently in 50-
  and 60-digit arithmetic; agreement is within 1e-14 relative (1e-13 where
  the closed form itself loses a digit). The quadrature nodes and weights
  are checked against the tables of the NIST Digital Library of
  Mathematical Functions, and doubling the number of nodes or panels
  changes nothing beyond rounding.
- The Moore 1972 estimates are checked against the one sample case with
  normal-force output that NWL TR-2796 prints (Appendix B, pp. B-52 and
  B-53: thirty values at six Mach numbers from 0.5 to 1.05), to half a
  unit of the last printed digit, in three separate groups. Ten values
  depend on neither departure from the listing and are reproduced by the
  public functions. Thirteen depend on the program's grid of body points
  and are reproduced by a replica of that grid kept in the tests. Seven
  are reproduced only with the table entry that is printed without its
  decimal point set to zero, as the program evidently ran; the tests
  reproduce them under that condition and record that the value the
  library uses misses them by up to 0.0017. The estimates are also
  checked against hand calculation where every table lookup falls on a
  tabulated value, the geometry against closed forms for cones and
  ogives, and the tables against the method evaluated between their Mach
  numbers. The comparison with measured small-arms coefficients given
  above is kept as a test in `openballistics-data`; its bounds record the
  disagreement found and are not a statement of accuracy.
- Miller's stability rule is checked against the worked examples of the
  2005 article (two twists and a chain of stability factors in three
  twists and two air temperatures, to the rounding of the article's own
  intermediate figures) and against six of the 40 twists of Table II of
  the 2009 article, chosen at the ends of its ranges of diameter, length
  and velocity, to the two printed decimals. The constant is checked
  against its derivation from the article's correlations and reference air
  density (they give 29.997, which the article rounds to 30). The
  plastic-tip form is checked against the ratio of the two forms printed
  in Tables 1 and 2 of Courtney and Miller, Part 2; the atmosphere of
  those tables is not stated, so their values themselves are not
  reproduced. These checks show that the published formula is implemented
  as printed, not that it is right for a given bullet.
- The SPIN-73 estimates are checked against the sample outputs printed in
  Picatinny Arsenal TR 4588 (its Tables 4 to 14), to the three printed
  decimals. Many digits of the inputs echoed on those printouts are
  doubtful in the available copy of the report, so the checks are kept in
  two separate groups. With inputs that are clearly legible: the spin
  damping (46 printed values), and the Magnus force (17) and pitch damping
  (17) of a square-based body. Only with inputs of which at least one
  digit is doubtful and was decided by another printed column of the same
  case: further values of those three (63, 49 and 9), and every check of
  the Magnus centre of pressure (33) and of the Magnus moment (12). **The
  Magnus moment and its centre of pressure, and the boattail terms of the
  Magnus force and of the pitch damping, have therefore been checked
  against the report's sample cases only conditionally on input digits
  that are doubtful in the available copy**: no boattailed sample case
  has clearly legible echoes of both its total length and its boattail
  length. The pitch damping of a boattailed body at Mach 4 is compared
  with no printed value. The report prints it clearly for five boattailed
  sample cases (its Tables 9, 12, 13, 14 and 15), none of which can serve
  as a check: on Tables 9, 12, 13 and 14 the total length or the boattail
  length has a doubtful digit that only the pitch damping column itself
  can decide, and the total length of Table 15 is illegible. The factor ½
  and sign of the spin damping, the Magnus moment and the pitch damping
  are checked against the stability sheet of the report's Table 14,
  conditionally on five doubtful inputs and, for the damping factors, on
  the unrounded value of the air density that the sheet echoes to five
  decimals.
- The reference projectile data are checked against the reports: the
  number of rounds and the sum of every printed column of every table,
  computed by a separately written program from the transcribed tables;
  individual cells typed from the tables; the relations
  that hold between printed columns (centre of pressure, gyroscopic
  stability factor from the two frequencies, spin from the frequencies and
  moments of inertia) within the rounding of the printed digits; the
  squared yaws, reductions and nodes against exact rational arithmetic;
  and the launch gyroscopic stability factors that BRL-MR-3810 states for
  the Ball M33 and API M8 (1.8 and 1.9; the API M8 at its highest node,
  Mach 2.640, since its launch Mach number of 2.642 is just above the
  tested range).
- The G1, Ingalls and small-sphere drag functions are integrated (by
  quadrature in the tests) into the Siacci space, time, inclination and
  altitude functions and compared with McCoy's G1 tables, the published
  Ingalls Table I and Miller Table M; the G1 and Ingalls functions also
  reproduce McCoy's Table 6.1. The G2, G5, G6, G7 and G8 tables agree with
  McCoy's Table 6.1 to its printed three decimals.
- The WebAssembly build, called through the JavaScript package, is checked
  against the native build on a set of scenarios covering every input kind;
  results agree to 1e-12 relative.
- Independent review of every numerical change.

## Limitations

- Results are approximate simulations of a physical model. They must be
  verified independently before any real-world use.
- The built-in G2, G5, G6, G7 and G8 tables come from a secondary
  distribution and have not been checked against the original BRL files.
  Other standard drag functions (such as RA4) are not built in; supply your
  own drag table. The built-in drag functions are defined only over the Mach
  ranges of their sources.
- The modified point-mass model keeps only the yaw of repose, not the
  transient yawing motion, and neglects the pitch-damping force and moment;
  the six-degree-of-freedom model (optional feature) includes both, but
  needs a complete set of aerodynamic coefficients and is much slower. It
  models a rigid, symmetric projectile without canted fins or rocket
  motor, and does not accept velocity-banded ballistic coefficients.
  The earth is flat in all models: gravity acts along the vertical at the
  muzzle, whose direction differs from the true local vertical by about
  1.6 × 10⁻⁴ rad per kilometre of horizontal distance; above the
  ellipsoid normal gravity is also inclined to the geodetic normal by
  about 8 × 10⁻⁷ rad per kilometre of height at mid-latitudes, which is not
  modelled either. With constant gravity the atmosphere is evaluated at the
  height above the muzzle's horizontal plane, without the earth's
  curvature; with normal gravity it is evaluated at the true height, but
  the geoid is taken parallel to the ellipsoid over the trajectory, so the
  altitude of the air is off by the change in geoid undulation between the
  muzzle and the projectile, which is not modelled (it can be bounded from a
  geoid model for the site). The wind
  is evaluated at the height above the muzzle's horizontal plane. Normal
  gravity is that of the WGS 84 ellipsoid, without the anomalies of the
  real earth's field.
- Stability factors and the aerodynamic jump come from the linearized
  theory of yawing motion: small yaw and coefficients taken at their
  small-yaw values. The aerodynamic jump needs a gyroscopically stable
  projectile and returns an error otherwise. Canted fins are not modelled.
- Humidity is handled by `SiteAtmosphere`; Army Standard Metro assumes its
  standard 78 % relative humidity. The speed of sound in humid air uses the
  ideal-gas mixture formulation of the standard atmospheres, which omits
  effects of a few parts in 10⁴.
- Truing of the spin drift determines one factor on
  (I_x p / (m d)) · C_Lα / C_Mα and cannot say which of the lift force
  coefficient, the overturning moment coefficient, the centre of gravity,
  the axial moment of inertia, the twist rate or the spin damping is in
  error; the corrected table is the caller's attribution. The correction
  is one number for the whole table: there is none that depends on the
  Mach number, none of the spin damping or Magnus coefficients, and no
  fit of the cant, the twist or the moments of inertia, whose errors go
  into the fitted number. A crosswind is fitted only with a stated
  uncertainty and as uniform along the range; an error of the latitude or
  azimuth is not modelled. The standard error is conditional on all of
  that being exact, and with realistic windages it is large.
- Truing and uncertainty analysis use linearised (first-order) confidence
  intervals and error budgets; they are accurate when the uncertainties
  are small enough that the impact is nearly linear in the inputs. Monte
  Carlo hit-probability intervals express sampling error only. A sampled
  input outside its valid range ends the analysis with an error, or is
  counted as a failed sample if asked; values are never clamped.
- A band from uncertain coefficient tables is the spread of the model's
  output under the uncertainties supplied, and no more: it contains no
  model error, the normal distribution of a published probable error or
  of measurement scatter is an assumption, the correlation of an error
  across Mach number is the caller's choice and changes the result
  substantially, and a perturbation of a table's nodes cannot represent an
  error in the shape of the curve between them. The uncertainty of the
  zero-yaw drag by Mach regime is not offered; only the
  ballistic-coefficient scale is. The stability flags of an analysis look
  at the muzzle and the target only, with zero-yaw coefficients.
- A sensitivity is a derivative, and a table with the shape-preserving
  cubic interpolation has points without one: wherever a rule for the
  slope of the curve at a node switches, the curve responds differently
  to a node value on the two sides. That happens at an interior node
  equal to a neighbour (a zero secant; the slope is zero unless the two
  secants agree in sign); at an end node equal to its neighbour, or where
  the slope of the parabola through the three end nodes is zero at the
  end (the end slope is set to zero when its sign differs from the end
  secant's); and at an end node whose two secants differ in sign, where
  that slope equals three times the end secant (its limit). Only the
  first two need equal nodes, and any term that moves nodes relative to
  one another (an independent, non-constant or absolute term) can meet
  one. The central difference there is the mean of the two one-sided
  derivatives, the sensitivity's difference check is half their
  difference (as large as the asymmetry, where at a smooth point it is
  (h/2)|y″|σ², 5 × 10⁻⁴ of the second-order variation for the step
  h = 10⁻³), and the error budget row built from it is unreliable. The
  check sees only the step of the difference, ±10⁻³ σ: a switch farther
  from the centre than that, even well within one σ, is not shown by it,
  and the comparison of the error budget with a Monte Carlo variance is
  then the check. Tables with linear interpolation have no such points.
- The reference projectile data are spark-range measurements at the Mach
  numbers and yaw levels that were fired, with round-to-round scatter and
  mostly one round per node; tables are not extrapolated beyond the
  tested Mach numbers, five cells that cannot be read in the scanned
  reports are given as illegible, and the caliber .50 nodes are not
  reduced to zero yaw. They do not include a drag model, spin damping,
  Magnus force or pitch damping tables.
- Borrowed coefficients (`ReferenceProjectile::borrow_for`) are another
  projectile's measurements. The transfer to another centre of gravity is
  exact only for an identical external shape; similarity is the caller's
  claim and is not verified; no correction is made for length, nose,
  boattail, diameter or Reynolds number; the pitch damping and Magnus
  coefficients are not borrowed; and the tables exist only at the
  reference's tested Mach numbers (at most Mach 2.21 for the 7.62 mm
  references). The comparison between the crate's projectiles is small and
  is not a bound on the error for any other bullet.
- The Moore 1972 estimates (`estimation::moore72`) are an empirical fit of
  1972 to a few artillery shells, with no error statistics in the report.
  They exist only from Mach 0 to 1.18, at zero yaw, and only for a body
  with a meplat, one cylinder and one conical boattail without a rotating
  band or step; every other body is refused. Against measurements of six
  small-arms bullets they were within about 10 to 15 % below Mach 1.05,
  and from Mach 1.05 to 1.16 the lift was about 19 % low and the
  overturning moment about 23 % high on average. A boattail steeper than
  about six degrees is computed as one of five degrees. The lift table
  depends on the drag description of the projectile it is made with. They do not make a supersonic
  spin-dependent trajectory possible from geometry alone.
- The SPIN-73 estimates (`estimation::spin73`) are an empirical fit of
  1973 to firing-range data, with the probable errors its report states
  and no comparison case below 20 mm. They give no Magnus moment for bodies
  longer than 6 calibres and no pitch damping for boattailed bodies from
  Mach 1.1 to 2.5 (the supersonic range of most rifle bullets), because
  part of the method could not be recovered from the available copy of
  the report; they give no lift force, overturning moment, yaw drag or
  pitch damping force at all. The Magnus moment is a small-yaw value, and
  the sign of the Magnus force is inferred. Their boattail terms and the
  Magnus moment have been checked against the report only conditionally
  on doubtful input digits. Values between the method's
  17 Mach numbers are interpolated by this library.
- Miller's stability rule (`empirical::MillerStability`) is an empirical
  fit for solid and solid-core bullets, giving the stability factor at the
  muzzle only. Its author's test gives the twist with a standard deviation
  of 2.8 % (about double on the stability factor) over bullets 3.14 to
  5.48 calibres long at 1120 to 3696 ft/s; it has no model below the
  speed of sound, and its velocity correction is crude. It underestimates
  the stability of plastic-tipped bullets (use the plastic-tip form, which
  was tested on three bullets only), of open-tip match bullets and of
  bullets with a core much less dense than the jacket. It does not replace
  the stability factor computed from a projectile's own coefficients.
- Lead assumes a target moving across the line of sight at constant speed;
  motion toward or away from the shooter is not modelled. The
  powder-temperature relation is whatever the user supplies; interior
  ballistics is not modelled.

## License

OpenBallistics is licensed under the Mozilla Public License 2.0
(see [LICENSE](LICENSE)). You may use the library in open-source or
closed-source software. If you change the library's own files and distribute
the result, those changed files must be made available under the same license.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). API documentation is built with
`cargo doc --open`; the TypeScript package documents every export in its
type definitions.
