# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.15.0] - 2026-12-22

### Added

- `openballistics::empirical` (experimental): `MillerStability`, Don
  Miller's empirical rule for the gyroscopic stability factor at the
  muzzle from a bullet's mass, diameter, length and rifling twist
  (`stability_factor`), and for the twist that gives a chosen stability
  factor (`twist_for`), from *Precision Shooting*, March 2005 and June
  2009. `with_muzzle_velocity` and `with_air_density` apply the rule's
  velocity and air density corrections (defaults: 2800 ft/s and
  0.075126 lb/ft³); `with_metal_length` uses the Courtney–Miller form for
  plastic-tipped bullets (arXiv:1410.5340). The results, `MillerEstimate`
  and `MillerTwistEstimate`, flag a bullet length or a velocity outside
  the cases the rule was tested on (3.14 to 5.48 calibres, 1120 to
  3696 ft/s, ends included). It is a fit, not a physical model, and nothing else in the
  library calls it.
- JavaScript and TypeScript package: `millerStabilityFactor` and
  `millerTwistFor` (experimental), with the types `MillerStability`,
  `MillerEstimate` and `MillerTwistEstimate` and the constants
  `MILLER_REFERENCE_MUZZLE_VELOCITY` and `MILLER_REFERENCE_AIR_DENSITY`.

## [0.14.0] - 2026-12-22

### Added

- Truing of the spin drift (experimental): `Truing::with_lift_moment_correction`
  fits one correction of the ratio of the lift force to the overturning
  moment coefficient of a spinning projectile to observed windages,
  carried by the table that `LiftMomentCorrection` names: `LiftForceScale`,
  `OverturningMomentScale` or `CenterOfGravityShift { normal_force }`.
  Windage determines one factor on (I_x p / (m d)) · C_Lα / C_Mα and
  nothing finer, so only one carrier can be selected; which one is the
  caller's attribution, not a finding of the fit. The twist, the moments
  of inertia, the spin damping, the Magnus coefficients and the cant are
  taken as given. New parameters and estimates
  (`Parameter::{LiftForceScale, OverturningMomentScale,
  CenterOfGravityShift, WindageOffset, Crosswind}` and the same variants
  of `ParameterEstimate`), with the accessors `lift_moment_correction`,
  `lift_force_scale`, `overturning_moment_scale`,
  `center_of_gravity_shift`, `windage_offset` and `crosswinds` of
  `TruingResult`.
- `Truing::with_windage_offset`: one windage zero offset shared by all
  configurations. `Truing::with_crosswind_uncertainty`: a uniform
  crosswind for a configuration, fitted together with the observation
  "0 ± the stated standard uncertainty" (generalised least squares with an
  error common to the windages of a string); its normalized residual is in
  the new field `TruingResult::prior_residuals`. A crosswind is never
  fitted freely.
- A fit of the correction requires the rotation of the earth on every
  shot, unless
  `Truing::with_earth_rotation_required(false)` says otherwise. It is
  refused with `Error::ParametersNotIdentifiable`, each with its own
  reason, when the confidence interval of the correction reaches a
  coefficient of zero; when the best-fitting correction is at or beyond
  a coefficient of zero (least squares asks for a drift of the opposite
  sign or for none, as with mirrored windages, for which the reason
  names the hand of the twist and the sign convention, and as can
  happen with windages whose uncertainty is comparable to the drift);
  when its estimate grows beyond any bound; and when
  a correction of the overturning moment makes the projectile
  gyroscopically unstable at the step that stops the fit while it is
  stable there without the correction (the reason adds that the lift
  force coefficient does not enter the stability factor). A fit that
  only reaches its iteration limit returns `Error::FitNotConverged`. A
  projectile that is unstable with the correction at its neutral value
  as well is reported as `Error::GyroscopicallyUnstable`.
- `Error::CorrectionLimitedByTable` (kind `CorrectionLimitedByTable` in
  JavaScript): a fitted shift of the centre of gravity is stopped by a
  value of the overturning moment table at a Mach number outside those,
  at the muzzle and at the observation distances, of the shots that use
  that table. The shift
  and its confidence interval must leave every value of the table with
  its sign; the error gives the Mach number of the value that reaches
  zero first, and whether the iteration or the interval reached it
  (`interval`).
- `Truing::expected_precision` (`ExpectedPrecision`,
  `ParameterStandardError`): the standard errors and correlations that a
  set of observations can give any of the parameters, from their kinds,
  distances and uncertainties alone, before their values are used.
- `TruingResult::corrected_spin_properties` and
  `TruingResult::coefficient_uncertainties`, and
  `LiftMomentCorrection::applied_to` and `LiftMomentCorrection::uncertainty`
  for values held by the caller: the spin properties with the corrected
  table, and the fit's uncertainty of the correction as a term of an
  uncertainty analysis. A value outside the domain of the correction (a
  scale factor that is not finite and positive, a shift that takes the
  overturning moment to zero or through it) is an
  `Error::InvalidParameter`.
- A fitted mark on coefficient tables (experimental):
  `CoefficientTable::is_fitted` and `marked_fitted`. A corrected table
  keeps its origin (given, estimated or borrowed) and is marked fitted in
  addition; the mark survives cloning, serialization, the perturbations of
  an uncertainty analysis and the forming of a table from two.
  `CoefficientOrigins::fitted` and `is_fitted` list the coefficients with
  such a table on every `TrajectoryPoint`, `MonteCarloResult` and
  `ErrorBudget`, and `CoefficientOrigins::is_all_given` is false when
  there is one. Serialized tables and records written before the mark
  existed read as not fitted, and with the `serde` feature a table or
  record without the mark serializes as before (the key `fitted` is left
  out of a table that is not fitted and of a record with no fitted
  table).
- A serialized `TruingResult` (`serde` feature) always carries the two
  new keys `prior_residuals` and `correction` (an empty list and `null`
  for a fit without a crosswind and without a correction). A result
  serialized before they existed, without them, still reads.
- JavaScript and TypeScript: the settings `liftMomentCorrection`,
  `windageOffset`, `crosswindUncertainties` and `earthRotationRequired` of
  `fitTruing`; the fitted parameter kinds `liftForceScale`,
  `overturningMomentScale`, `centerOfGravityShift`, `windageOffset` and
  `crosswind`; `priorResiduals` and `liftMomentCorrection` on the result;
  `expectedTruingPrecision`, `correctedSpinProperties` and
  `truedCoefficientUncertainties`; `fitted: true` on a coefficient table
  that is fitted (optional on input, left out of a table that is not
  fitted); and the list `fitted` on every `coefficientOrigins`, always
  present next to `borrowed` and `estimated` and empty when no table is
  fitted, so that `origins.fitted.includes(name)` needs no guard. A
  result of `fitTruing` always has `priorResiduals` (empty without a
  crosswind).
- Examples `trued_spin_drift` (`openballistics-data`) and
  `trued-spin-drift` (TypeScript): a correction fitted to synthetic
  windages of an illustrative bullet with borrowed coefficients, with the
  precision the observations can give, a fit that is refused, and the band
  of the windage before and after.

## [0.13.0] - 2026-12-22

### Added

- Coefficient origins (experimental): every `CoefficientTable` and
  `YawCoefficientTable` records where its numbers come from,
  `CoefficientOrigin::Given` (the caller's own, the default),
  `Estimated { method }` (`EstimationMethod::Spin73` or `Moore72`) or
  `Borrowed { reference }`, read with `origin()`. The tables built by
  `estimation::spin73` and `estimation::moore72` are marked as estimates,
  `CoefficientTable::marked_borrowed` marks a table taken over from
  another projectile, and the mark survives cloning, serialization and
  the perturbations of an uncertainty analysis.
  `SpinProperties::coefficient_origin` and `coefficient_origins`, and
  `Shot::coefficient_origins`, report them, and every `TrajectoryPoint`,
  `MonteCarloResult` and `ErrorBudget` carries the new field
  `coefficient_origins` (`CoefficientOrigins`): the coefficients whose
  table is borrowed and those whose table is estimated. Results that are
  plain numbers (zero angle, zero ranges, lead, truing fit, nominal
  impact, sensitivities) carry no record.
- `UncertaintyAnalysis::coefficient_origins` (experimental): the record
  of the analysed shot, for the nominal impact and the sensitivities,
  which carry none.
- Transfer of a moment coefficient to another centre of gravity on the
  same external shape (experimental), in `stability`:
  `transfer_moment_coefficient` forms Ĉ_M = C_M + Δ C_N for the pair of
  the overturning moment and the normal force, or of the Magnus moment
  and the Magnus force (McCoy, *Modern Exterior Ballistics*, Table 2.1),
  with the shift Δ as a `CenterOfGravityShift` in calibres, positive
  toward the tail; `normal_force_table` forms C_Nα = C_Lα + C_D
  (McCoy (13.72)); `shift_uncertainty` gives the uncertainty of a
  transferred coefficient from an uncertain shift, for an uncertainty
  analysis. The result covers the Mach numbers common to both tables and
  nothing beyond them; tables without a common interval give the new
  `Error::CoefficientTablesDoNotOverlap`. The transfer is exact for one
  external shape only, which the library cannot check.
- `openballistics-data`: the dimensions of the reports' dimensioned
  sketches (experimental): `ReferenceProjectile::external_shape` returns
  an `ExternalShape` with the total length, nose length, ogive radius,
  meplat diameter, boattail length and boattail angle in calibres, as
  BRL-MR-3733 Figures 3 to 5, BRL-MR-3810 Figure 4 and BRL-MR-3476
  Figures 2 and 3 give them (a dimension a sketch does not give is
  absent), and
  `PhysicalCharacteristics::center_of_gravity_from_nose_calibers` the
  centre of gravity measured from the nose tip.
- `openballistics-data`: borrowing the measured coefficients of a
  reference projectile for a similar bullet (experimental, a named
  approximation that nothing uses by default).
  `ReferenceProjectile::borrow_for` takes an `OwnProjectile` (the
  caller's `ProjectileGeometry` and centre of gravity) and returns
  `BorrowedCoefficients`: the reference's lift force table unchanged and
  its overturning moment table transferred to the caller's centre of
  gravity with the normal force C_Nα = C_Lα + C_D of the reference's own
  rounds (`ReferenceProjectile::normal_force_table`), both marked
  `CoefficientOrigin::Borrowed` and both limited to the Mach numbers the
  reference has. The normal force table it returns is marked as borrowed
  too, so that a transfer repeated with it is. `differences` reports the differences between the two
  bodies (`ShapeDifferences`), `warnings` what the caller should know
  (`BorrowWarning`: differences larger than any within the groups of
  similar projectiles of the crate, with the `STUDY_SPAN_…` constants; a
  different diameter; nodes not reduced to zero yaw; single-round nodes;
  the widest gap between nodes), `apply_to` sets the tables on the
  caller's `SpinProperties`, and `node_scatter_uncertainties` and
  `shift_uncertainty` give the terms of an uncertainty analysis. There is
  no automatic choice of reference, no threshold of similarity and no
  default uncertainty for the difference of the shapes. New example
  `borrowed_coefficients`.
- `estimation::ProjectileGeometry::boattail_angle`: the angle between
  the cylinder and the surface of the conical boattail (negative for a
  flare, absent without either).
- `CoefficientTable::marked_estimated`: marks a table as the estimate of
  a method of this library, for code that rebuilds such a table from its
  points (the bindings use it).
- JavaScript and TypeScript: everything above. A `CoefficientTable` has
  the optional field `origin` (`CoefficientOrigin`: `given`, `estimated`
  with a `method`, or `borrowed` with a `reference`), which the tables
  returned by `spin73CoefficientTable`, `moore72CoefficientTable` and the
  new functions carry; new functions `coefficientOrigins` (the record of
  a shot, for results that are plain numbers), `normalForceTable`,
  `transferMomentCoefficient`, `shiftUncertainty`, `boattailAngle`,
  `referenceExternalShape`, `borrowCoefficients` and
  `borrowedNodeScatterUncertainties`, the constant `BORROW_STUDY_SPANS`,
  the types `CoefficientOrigins`, `ReferenceExternalShape`,
  `OwnProjectile`, `ShapeDifferences`, `BorrowWarning` and
  `BorrowedCoefficients`, and the error kind
  `CoefficientTablesDoNotOverlap` (an `InvalidInputError`). New example
  `borrowed-coefficients.ts`.

### Changed

- Two `CoefficientTable`s (and two `YawCoefficientTable`s) are now equal
  only if their origins are equal too. A table built by `estimation::spin73`
  or `estimation::moore72` therefore no longer equals a table built by
  hand from the same points. No computed value changes.
- With the `serde` feature, a serialized `CoefficientTable` or
  `YawCoefficientTable` has the new field `origin`, and a serialized
  `TrajectoryPoint`, `MonteCarloResult` or `ErrorBudget` the new field
  `coefficient_origins`. Input without these fields is read as before
  (the caller's own numbers; nothing borrowed or estimated).
- JavaScript and TypeScript: every `TrajectoryPoint`, `MonteCarloResult`
  and `ErrorBudget` has the new field `coefficientOrigins` (two lists,
  empty when every table is the caller's own), and the tables returned by
  `spin73CoefficientTable` and `moore72CoefficientTable` the new field
  `origin`. No other value changes.

## [0.12.0] - 2026-12-22

### Added

- `estimation::moore72` (experimental): empirical estimates of the
  zero-yaw normal-force slope, its centre of pressure, the pitching
  moment slope about the nose and the overturning moment slope about the
  centre of gravity, from Mach 0 to 1.18, for a body with a meplat nose,
  one cylinder and one conical boattail; a partial port of the
  normal-force routine of F. G. Moore, NWL Technical Report TR-2796
  (1972). `Moore72Geometry` is built from a `Profile`, a
  `ProjectileGeometry`, a table of points or stated dimensions;
  `estimate_coefficients` and `coefficients_at` give the estimate
  (`Moore72Estimate`, `Moore72Node`, `Moore72Warning`), and
  `overturning_moment_table`, `lift_force_table` (C_Lα = C_Nα − C_D0 with
  the projectile's own drag coefficient, taken from the `Projectile` as
  its trajectory takes it) and `apply_to` give tables for the spin
  properties of a `Projectile`. A lift table in which the projectile's
  drag steps (at a velocity band bound between different ballistic
  coefficients, or at a zone limit of the Ingalls or small-sphere law)
  accepts only linear interpolation. A step is a difference of more than
  rounding between the drag at two neighbouring `f64` Mach numbers, and a
  table that is not linear leaves out a Mach number closer than 1.5e-11
  to the one before it (figures in the documentation of
  `lift_force_table`); any other rule is refused with the new
  `Error::Moore72LiftForceStep`, and velocity bands without a speed of
  sound with the new `Error::Moore72SpeedOfSoundMissing`. Bodies outside
  the offered class are refused with the
  new `Error::Moore72GeometryWithheld`. It is a separately named
  empirical option that nothing uses by default, and a rough estimate for
  small arms: its documentation gives a comparison with measured
  coefficients of six bullets (rms 11 to 14 % below Mach 1.05; lift about
  19 % low and overturning moment about 23 % high from Mach 1.05 to
  1.16).
- `DragModel::mach_nodes`, a provided method: the Mach numbers at which
  a drag model changes piece (the points of a table, both sides of the
  zone limits of the Ingalls and small-sphere laws); empty by default.
  The Moore 1972 lift force table samples the drag there.
- `Projectile::own_drag_coefficient` (JavaScript: `ownDragCoefficient`):
  the zero-yaw drag coefficient of
  the projectile itself, C_D,ref(M) m/(C d²), the one the trajectory
  already used for its stability factors.
- JavaScript: `estimateMoore72`, `moore72CoefficientsAt`,
  `moore72CoefficientTable`, `MOORE72_MACH_RANGE` and
  `MOORE72_SAMPLE_MACH_SPAN`, with the error kind
  `Moore72GeometryWithheld` thrown as a `NotAvailableError`.
- Examples `moore72_coefficients` (Rust) and `moore72-coefficients.ts`.

## [0.11.0] - 2026-12-22

### Added

- `uncertainty` (experimental): uncertain aerodynamic coefficient tables
  in the Monte Carlo analysis, the sensitivities and the error budget, for
  the nine tables of `SpinProperties` used by the modified point-mass and
  six-degree-of-freedom models. `CoefficientUncertainties` holds
  independent terms (`with`, `with_shared` for one deviate over several
  coefficients); a `CoefficientUncertainty` is relative or absolute
  (`CoefficientScale`), constant or a profile of Mach-number knots that is
  never extrapolated (`MachProfile`), fully correlated or independent
  across Mach number (`MachCorrelation`), and normal or uniform
  (`Deviate`). `UncertaintyAnalysis::with_coefficient_uncertainties`
  attaches them. The perturbation acts on the node values of each table.
- `uncertainty::FailedSamples` and
  `UncertaintyAnalysis::with_failed_samples`: with `Count`, a sample whose
  trajectory fails (from a coefficient term or a scalar input) is recorded
  in `MonteCarloResult::failures` (`SampleFailure`, `SampleFailureKind`)
  and counted as a miss instead of ending the analysis;
  `MonteCarloResult::failure_fraction` gives the fraction with its
  Clopper–Pearson interval. The default, `Abort`, is the previous
  behaviour.
- `MonteCarloResult::stability_flags` (`StabilityFlag`): with coefficient
  terms, the samples whose trajectory ran although the linear theory's
  gyroscopic or dynamic stability condition fails at the muzzle or at the
  target. `gyroscopically_unstable_samples` and
  `dynamically_unstable_samples` give the counts, and are `None` where a
  criterion could not be formed (for example without a pitch damping
  table): not evaluated is reported apart from none flagged. The modified
  point-mass model rejects a gyroscopically unstable sample, which is
  then a failure, so only the point-mass and six-degree-of-freedom models
  can give a positive gyroscopic count.
- With the `serde` feature, `CoefficientUncertainties`, `CoefficientTerm`,
  `CoefficientUncertainty`, `MachProfile`, `CoefficientScale`,
  `MachCorrelation` and `Deviate` are serializable; deserialization
  validates them by the rules of an analysis.
- `stability::CoefficientKind`, `SpinProperties::coefficient_table` and
  `Error::CoefficientPerturbationInvalid` (a perturbed table that is not
  finite).
- `statistics::standard_deviation_from_probable_error`,
  `pooled_standard_deviation` and `standard_error_of_mean`.
- `estimation::spin73::pitch_damping_uncertainty` and
  `magnus_moment_uncertainty`: the report's probable errors as coefficient
  uncertainties, under a stated assumption of normality.
- `openballistics-data`: `ReferenceProjectile::repeat_shot_scatter`
  (`RepeatShotScatter`: pooled standard deviation of the repeat shots and
  its degrees of freedom) and `node_scatter_uncertainty`.
- JavaScript package: `coefficientUncertainties` and `failedSamples` on an
  analysis; `failures`, `sampleIndices`, `stabilityFlags`,
  `gyroscopicallyUnstableSamples`, `dynamicallyUnstableSamples` (absent
  where not evaluated), `samples` and `failureFraction` on a Monte Carlo
  result; `standardDeviationFromProbableError`,
  `spin73PitchDampingUncertainty`, `spin73MagnusMomentUncertainty`,
  `referenceRepeatShotScatter` and `referenceNodeScatterUncertainty`; the
  error kind `CoefficientPerturbationInvalid` (an `OutOfRangeError`).
- Examples `spin_drift_band` (Rust, in `openballistics-data`) and
  `spin-drift-band.ts`: spin drift as a band, with each coefficient's
  share.

### Changed

- `uncertainty` (experimental API): `Input` has the new variant
  `CoefficientTerm { term, knot }` and is no longer a field-less enum, so
  a cast `Input as usize` no longer compiles. `Sensitivity` has the new
  fields `height_difference_check` and `windage_difference_check`,
  `MonteCarloResult` the new fields `samples`, `failures`,
  `sample_indices` and `stability_flags`, and `HitProbability` the new
  field `failed`. In the JavaScript package the corresponding objects gain the
  same fields, and rows of `sensitivities` and of the error budget for a
  coefficient term have the input name `"coefficientTerm"`. Results for
  analyses without coefficient terms are unchanged, bit for bit.

## [0.10.0] - 2026-12-21

### Added

- `estimation::spin73` (experimental): empirical estimates of the spin
  damping, Magnus force, small-yaw Magnus moment (with its centre of
  pressure) and pitch damping coefficients from a projectile's total,
  nose and boattail lengths and centre of gravity, at 17 Mach numbers
  from 0.01 to 5. A partial port of R. H. Whyte's SPIN-73 program
  (Picatinny Arsenal Technical Report 4588, 1973), offered as a
  separately named option that nothing uses by default. Types
  `Spin73Geometry` (also from a `ProjectileGeometry` and
  `MassProperties`), `Spin73Estimate`, `Spin73Node`, `Spin73ReportRow`,
  `Spin73Coefficient`, `Spin73Warning` and `Spin73ProbableError`; function
  `estimate_coefficients`; constants `MACH_NUMBERS`,
  `PITCH_DAMPING_PROBABLE_ERRORS` and `MAGNUS_MOMENT_PROBABLE_ERRORS`.
  `Spin73Estimate::coefficient_table`, `coefficient_table_between` and
  `apply_to` build coefficient tables for `SpinProperties`. Coefficients
  are converted from the report's pd/2V and qd/2V normalisation to the
  library's. Not provided, because part of the method could not be
  recovered from the available copy of the report: the Magnus moment and
  the Magnus centre of pressure of bodies longer than 6 calibres, and the
  pitch damping of boattailed bodies from Mach 1.1 to 2.5.
  `Spin73Geometry::with_meplat_diameter` and `with_band_diameter` state
  the meplat and rotating band diameters, which enter no coefficient, so
  that the report's limits on them are checked; `from_geometry` carries
  them over.
- `Error::Spin73CoefficientWithheld`, returned when a SPIN-73 coefficient
  table is requested over Mach numbers where the coefficient is not
  provided.
- JavaScript package: `estimateSpin73` and `spin73CoefficientTable`
  (experimental) for the SPIN-73 estimates, with the constants
  `SPIN73_MACH_NUMBERS`, `SPIN73_PITCH_DAMPING_PROBABLE_ERRORS` and
  `SPIN73_MAGNUS_MOMENT_PROBABLE_ERRORS` and the types `Spin73Geometry`,
  `Spin73Estimate`, `Spin73Node`, `Spin73ReportRow`, `Spin73Coefficient`,
  `Spin73Warning`, `Spin73TableOptions` and `Spin73ProbableError`. The
  geometry takes optional `meplatDiameter` and `bandDiameter`. The
  error kind `Spin73CoefficientWithheld` is thrown as a
  `NotAvailableError`.

## [0.9.0] - 2026-12-21

### Added

- New crate `openballistics-data`: the spark-range measurements of ten
  small-arms projectiles (the APIT M20 in two tracer states) from
  R. L. McCoy's BRL Memorandum Reports
  BRL-MR-3733 (7.62 mm match bullets), BRL-MR-3810 (caliber .50 Ball M33,
  API M8 and APIT M20) and BRL-MR-3476 (5.56 mm SS-109, M855, L110 and
  M856). `ReferenceProjectile` gives every round as printed (`Round`,
  `Cell`, `Printed`, `Note`, `TracerDragRound`), the measured
  `PhysicalCharacteristics`, and the overturning moment and lift force
  coefficients as measured nodes (`CoefficientNode`, `YawReduction`):
  single rounds and means of repeat shots, with linear tables that are
  not extrapolated (`coefficient_table`, `spin_properties`). The two
  choices of the library in forming nodes are the public constants
  `REPEAT_SHOT_MACH_WIDTH` and `RANGE_VALUE_TOTAL_YAW_LIMIT_DEGREES`;
  `CoefficientNode::largest_total_yaw` gives the largest yaw among the
  rounds of a node. `no_std` with `alloc`; optional `serde`
  serialization.
- JavaScript `referenceProjectiles`, `referenceData` and
  `referenceSpinProperties`, with the error kind
  `ReferenceDataNotAvailable`, thrown as the new `NotAvailableError`
  (valid input, but the data do not exist); the WebAssembly bindings include the
  reference projectile data through their default feature
  `reference-data`.
- `units::MomentOfInertia::from_gram_square_centimeters` and
  `gram_square_centimeters`; JavaScript `units.fromGramSquareCentimeters`
  and `toGramSquareCentimeters`.

## [0.8.0] - 2026-12-21

### Added

- Mass properties from geometry: `estimation::Profile` (with
  `ProfileBuilder`, `ProfileSegment` and `Curvature`) describes the outline
  of a solid of revolution from straight segments and circular arcs;
  `estimation::Body` combines an outer profile with inserts of other
  densities and cavities, including inserts that span several parts such
  as a polymer tip; `Body::mass_properties` returns an
  `estimation::MassProperties` with the mass, volume, centre of gravity
  and axial and transverse moments of inertia. Straight segments are
  integrated in closed form and arcs by 10-point Gauss–Legendre quadrature
  on panels of at most π/8 of arc.
- `estimation::Profile::from_geometry`: the profile of the body a
  `ProjectileGeometry` describes, with the nose arc found from the
  headshape parameter.
- `estimation::MassProperties::scaled_to_mass`: the properties rescaled to
  a weighed mass.
- `estimation::Profile::radius_at` and `Profile::radius_ahead_of`: the
  radius of a profile at an axial coordinate (at a step, the base side
  and the nose side).
- `units::Volume`, with cubic metres, cubic centimetres and cubic inches.
- `Error::RegionNotNested` (JavaScript kind `RegionNotNested`, an
  `InvalidInputError`): an insert or cavity is not inside the body.
- JavaScript: `massProperties` (a body is an outer profile and density
  with one ordered list of `regions`; a region without a density is a
  cavity), `profileFromGeometry`, `radiusAt`, `radiusAheadOf`, and the
  `units.fromCubicCentimeters`, `toCubicCentimeters`, `fromCubicInches`
  and `toCubicInches` conversions.
- The `mass_properties` example.

### Fixed

- `units::Area::from_square_centimeters` and `Area::square_centimeters`
  are now correctly rounded (they divide and multiply by 10⁴ where they
  multiplied and divided by the inexact 10⁻⁴). A result can differ from
  the earlier one by one unit in the last place.

## [0.7.0] - 2026-11-29

### Added

- `drag::G1Drag` (JavaScript `{ kind: "g1" }`): the G1 standard drag
  function, evaluated from all 2947 printed values of Table Ia of War
  Department Document No. 1107, *Exterior Ballistic Tables Based on
  Numerical Integration* (1924), with log G interpolated through every
  printed value by a shape-preserving cubic in ln(v²/100). Defined from 10
  to about 1813.8 m/s (Mach 0.0293 to 5.312); a Mach number outside is
  `Error::MachOutOfRange`. Above 1200 m/s (Mach 3.514) the 1924 values are
  the table authors' extrapolation, used as printed. Agrees with the G1
  column of McCoy's Table 6.1 within 0.00056 from Mach 0.5 to 4.0.
- `drag::G2Drag`, `G5Drag`, `G6Drag`, `G7Drag` and `G8Drag` (JavaScript
  `{ kind: "g2" }`, `"g5"`, `"g6"`, `"g7"`, `"g8"`), experimental: the G2,
  G5, G6, G7 and G8 standard drag functions. The tables are the BRL
  standard drag functions as distributed by JBM Ballistics
  (jbmballistics.com), who state that they obtained them from BRL; they
  have not been checked against the original BRL table files, which are not
  publicly available, and agree with McCoy's Table 6.1 at its 22 Mach
  numbers to its printed three decimals. All points are used as distributed,
  interpolated in Mach number by a shape-preserving cubic. Defined from
  Mach 0 to 5; a Mach number outside is `Error::MachOutOfRange`.

## [0.6.1] - 2026-11-29

### Changed

- With normal gravity (`Shot::with_normal_gravity`, JavaScript
  `normalGravity`) the atmosphere is evaluated at the projectile's true
  height, the muzzle altitude plus its change in height above the WGS 84
  ellipsoid from the muzzle, instead of the muzzle altitude plus its height
  above the muzzle's horizontal plane. The difference is the earth's
  curvature, about x²/2R (0.08 m at 1 km, 0.31 m at 2 km), so the air is
  slightly thinner downrange. Example: a .308 in, 168 grain bullet with a
  linearly interpolated drag table (McCoy's Appendix A zero-yaw curve) at
  2600 ft/s and 14.95 mil elevation, from a muzzle at 45° latitude, 1000 m
  above the ellipsoid and 1000 m above sea level, fired toward azimuth 30°
  in the standard atmosphere: the remaining velocity rises by 2.9e-4 m/s
  (9.2e-7 relative) at 1000 m and by 1.4e-3 m/s (6.3e-6 relative) at
  2000 m, and the height of the path by 0.015 mm and 0.36 mm. Shots with
  constant gravity are unchanged. The wind is still evaluated at the height
  above the muzzle's horizontal plane. The geoid is taken parallel to the
  ellipsoid over the trajectory; the change in geoid undulation between the
  muzzle and the projectile is not modelled.

## [0.6.0] - 2026-11-29

### Added

- `Error::WindBoundarySliding` (JavaScript kind `WindBoundarySliding`, a
  `TrajectoryError` with `horizontalRange` and `time`): returned when the
  projectile has exactly zero horizontal speed on a wind discontinuity and
  the wind on each side pushes it toward the other, so that it would slide
  along the discontinuity, a motion a piecewise wind does not define. It is
  also returned when the projectile reaches a discontinuity at a horizontal
  speed that the wind beyond stops within about 1e-13 m while the wind
  behind pushes it back, instead of following that oscillation with ever
  shorter steps.
- `trajectory::MIN_WIND_DISCONTINUITY_SPACING` (1e-9 m), the closest
  spacing of wind discontinuities the solver resolves reliably.

### Changed

- `RangeSegmentedWind::new` (and the JavaScript `rangeSegmented` wind)
  refuses segment starts less than 1e-9 m apart with `InvalidParameter`.
- A wind model whose `next_discontinuity` is not strictly greater than its
  argument (or `previous_discontinuity` not strictly less) now makes the
  trajectory return `InvalidParameter` instead of looping without end.

### Fixed

- Range-segmented and other discontinuous winds: a step that starts with
  exactly zero horizontal speed (a bore vertical in horizontal range, or a
  turning point) now finds the wind boundary its horizontal motion reaches,
  taking the direction from the horizontal acceleration, or from the step's
  own displacement when that is zero too. Such a step previously used the
  wind of the interval it started in beyond the boundary. On a boundary,
  the interval to continue in is chosen from the winds on both sides.
- A sign change of the horizontal speed within a step is no longer missed
  when the speed at the start of the step is so small that its product with
  the speed at the end underflows to zero, which could leave a projectile
  oscillating about a wind boundary in the wrong interval or end the
  computation with `TooManySteps`. Ordinary trajectories are unchanged.
- A projectile oscillating about a wind discontinuity: the point where its
  horizontal speed reverses is now set to exactly zero speed, and a
  discontinuity is landed on to within 1e-13 of the distance still to go
  rather than 1e-13 m, so oscillations with sub-nanometre excursions are no
  longer pumped up by landing errors until they cross a neighbouring
  discontinuity. Other results with wind discontinuities may change by
  amounts of the order of the integration and event tolerances (about
  1e-12 relative), because the tighter landing changes the adaptive step
  sequence.

## [0.5.0] - 2026-11-29

### Added

- `drag::IngallsDrag`: the Ingalls (Mayevski–Zaboudski) drag function,
  evaluated from the seven-zone retardation law of Ingalls' Ballistic
  Tables (Artillery Circular M, 1917) with the Army Standard Metro density
  0.075126 lb/ft³ and speed of sound 1120.27 ft/s, for Mach 0 to
  3600/1120.27.
- `drag::SmallSphereDrag`: D. G. Miller's drag function for spheres 0.3 to
  1 in. in diameter (UCRL-52755, 1979, Table 1), for Mach 1/1120.27 to
  4481.1/1120.27.
- The JavaScript package accepts the drag models `{ kind: "ingalls" }` and
  `{ kind: "smallSphere" }`.

### Changed

- The message of `Error::MachOutOfRange` now refers to the drag model's
  range rather than a drag table's, since analytic models report it too.

## [0.4.0] - 2026-11-29

### Added

- `gravity` module: `normal_gravity` (the WGS 84 normal gravity at a
  geodetic latitude and ellipsoidal height, from the closed expressions of
  NIMA TR8350.2) and `NormalGravity`, set with `Shot::with_normal_gravity`,
  which evaluates the magnitude of gravity at the projectile's position in
  every trajectory model. `Error::GravityHeightOutOfRange` for heights
  outside −1 km to 100 km. The JavaScript package adds `normalGravity`, the
  shot field `normalGravity` and the error kind `GravityHeightOutOfRange`.
- `estimation` module: `estimate_drag` estimates the zero-yaw drag
  coefficient and its components from a `ProjectileGeometry`, by McCoy's
  MC DRAG method (BRL Technical Report ARBRL-TR-02293), returning a
  `DragEstimate` with `DragComponents`, `DragEstimateWarning`s and
  `drag_table` for use in a trajectory; `REPORT_MACH_NUMBERS`,
  `MAX_THICKNESS_RATIO`, `MIN_REYNOLDS_NUMBER`;
  `Error::DragEstimateMachUnverified` for Mach numbers in the band from 1
  to 1 + 0.37 τ^1.85 where the method's head drag could not be verified,
  and `Error::DragTableSpansUnverifiedBand` when a table would interpolate
  across that band (`drag_table_interpolating_unverified_band` does so
  explicitly). The JavaScript package adds `estimateDrag`,
  `estimatedDragTable`, `unverifiedMachBand`, `REPORT_MACH_NUMBERS` and the
  error kinds `DragEstimateMachUnverified` and
  `DragTableSpansUnverifiedBand`.

## [0.3.0] - 2026-11-29

### Added

- `truing` module (experimental): `Truing` fits the muzzle velocity, a
  ballistic-coefficient scale factor and drag corrections at Mach knots to
  `Observation`s (height, windage, velocity, time of flight) of one or more
  `Configuration`s by Levenberg–Marquardt least squares, returning a
  `TruingResult` with typed `ParameterEstimate`s (estimate, standard error,
  confidence interval) and the correlation matrix; `ObservationUncertainty::RelativeOnly`
  estimates the uncertainty scale and uses Student-t intervals;
  `ballistic_coefficient_from_velocities` fits two measured velocities.
- `uncertainty` module (experimental): `UncertaintyAnalysis` with
  `monte_carlo` (impacts, mean, covariance, percentiles, hit probability
  with Clopper–Pearson and Wilson intervals), `sensitivities`,
  `error_budget` and `nominal_impact` (sensitivities as the impact change
  per standard deviation with elasticities, variances as `Area`), over
  `UncertainInputs` with normal
  or uniform `Distribution`s, for circular or rectangular `Target`s. Random
  numbers come from any caller-supplied `RandomSource` (any
  `FnMut() -> u64`); no generator is bundled.
- `statistics` module (experimental): normal and Student-t distribution
  functions and quantiles, the regularized incomplete beta function and
  its quantile, Clopper–Pearson and Wilson intervals, uniform and normal
  deviates.
- `drag::CorrectedDrag`, a drag model times a correction factor linear in
  Mach number between knots; `DragModel` for references to drag models.
- `BallisticCoefficient::scaled` and `bands`; `Shot::muzzle_velocity` and
  `Shot::cant`.
- `units::Area` (square metres, square centimetres, square inches).
- Errors `SpecialFunctionNotConverged`, `ParametersNotIdentifiable`,
  `FitNotConverged` and `DragCorrectionOutOfRange`.
- In the JavaScript package: `fitTruing`,
  `ballisticCoefficientFromVelocities`, `monteCarlo` (seeded ChaCha20),
  `sensitivities`, `errorBudget` and `nominalImpact`, and the new error
  kinds.
- Examples `truing` and `hit_probability`.

## [0.2.0] - 2026-11-29

### Added

- Six-degree-of-freedom rigid-body model behind the new Cargo feature
  `six-dof`: `trajectory::Model::SixDegreesOfFreedom` and
  `trajectory::SixDofLaunch` (initial pitch, yaw and transverse angular
  velocities); `TrajectoryPoint::angle_of_attack`,
  `angle_of_attack_vertical`, `angle_of_attack_horizontal`, `axis`,
  `angular_velocity` and `axis_length_error`;
  `AdaptiveTolerances::with_axis` and `with_angular_momentum`, with their
  getters.
- `SpinProperties::with_pitch_damping_force` and `pitch_damping_force`
  (the coefficient sum C_Nq + C_Nα̇).
- In the JavaScript package (which always includes the
  six-degree-of-freedom model): the `sixDegreesOfFreedom` model kind, the
  `pitchDampingForce` spin property, the `axisTolerance` and
  `angularMomentumTolerance` integrator settings, and the `angleOfAttack`,
  `angleOfAttackVertical`, `angleOfAttackHorizontal`, `axis`,
  `angularVelocity` and `axisLengthError` results.
- Modified point-mass model: `trajectory::Model` (`PointMass`, the
  default, and `ModifiedPointMass`), `trajectory::YawOfRepose`
  (`LieskeReiter`, the default, `Classical` and `Bradley`) and
  `Shot::with_model`, `Shot::with_yaw_of_repose_limit` (default 5°);
  `TrajectoryPoint::yaw_of_repose`,
  `yaw_of_repose_vertical` and `yaw_of_repose_horizontal`. Spin drift is
  the windage of the modified point-mass solution. With the earth's
  rotation, the yaw-of-repose balance uses the inertial rate of turn of the
  flight path and the inertial spin (an earlier unreleased form doubled the
  earth-rotation coupling, about 0.04 in at 1000 yd for a .308 bullet
  fired east on the equator).
- `SpinProperties::with_magnus_force`, `with_yaw_drag`,
  `with_overturning_moment_yaw_term` and
  `with_yaw_dependent_magnus_moment`, with their getters;
  `stability::YawCoefficientTable` (a coefficient versus Mach number and
  total angle of attack); `AerodynamicCoefficients::magnus_force`.
- Error variants `YawOutOfRange`, `YawOfReposeNotConverged` and
  `YawOfReposeTooLarge`.
- In the JavaScript package: the `model` shot field, the `magnusForce`,
  `yawDrag`, `overturningMomentYawTerm` and `yawDependentMagnusMoment`
  spin properties, the optional `magnusForce` coefficient, the
  `yawOfRepose`, `yawOfReposeVertical` and `yawOfReposeHorizontal`
  results, the `yawOfReposeLimit` shot field, and the `YawOutOfRange`,
  `YawOfReposeNotConverged` and `YawOfReposeTooLarge` error kinds.

- JavaScript and TypeScript package `openballistics` (in
  `packages/openballistics`) over a WebAssembly build of the library:
  `init`, `trajectory`, `zero`, `zeroRanges`, `lead`, `airAt`,
  `dragCoefficient`, `convertBallisticCoefficient`, `muzzleVelocityAt`,
  `units` conversion helpers, `VERSION`, and typed error classes.
- WebAssembly bindings crate `openballistics-wasm` (not published).
- Example program `export_reference` and TypeScript examples for Node and
  a browser bundle.
- Earth rotation: `effects::EarthRotation` (latitude and azimuth of the
  line of sight)
  and `Shot::with_earth_rotation`, adding the Coriolis acceleration with the
  full rotation vector (ω from WGS 84).
- Spin and stability: the `stability` module with `CoefficientTable`,
  `Twist`, `SpinProperties`, `AerodynamicCoefficients`,
  `StabilityParameters`, `LinearStability` (gyroscopic and dynamic
  stability factors, exact and first-order epicyclic modes, dynamic
  stability criterion), `EpicyclicMode` and `linear_stability`;
  `Projectile::with_spin`; `TrajectoryPoint::spin_rate`,
  `gyroscopic_stability` and `dynamic_stability`, with the spin rate
  integrated along the path.
- Aerodynamic jump due to the wind at the muzzle:
  `effects::aerodynamic_jump`, `MuzzleConditions`, `AerodynamicJump` and
  `Shot::with_aerodynamic_jump`.
- `MuzzleConditions`, `AerodynamicCoefficients`, `StabilityParameters`,
  `AerodynamicJump` and `EpicyclicMode` are `#[non_exhaustive]`; build the
  inputs with `MuzzleConditions::new` or `Default` and their `with_*`
  methods.
- The reported stability factors are absent (`None`) at points where a
  coefficient table used only for them does not cover the Mach number
  (tables are never extrapolated), where C_Mα is zero (S_g) or where the
  damping term H is zero (S_d). The spin damping table must cover the
  whole flight.
- `MomentOfInertia` and `AngularVelocity` unit types.
- Error variants `InvalidCoefficientTable`, `MissingProjectileData` and
  `GyroscopicallyUnstable`.
- In the JavaScript package: `earthRotation`, `aerodynamicJump` and
  `projectile.spin` shot fields, `spinRate`, `gyroscopicStability` and
  `dynamicStability` results, `linearStability`,
  `linearStabilityFromParameters` and `aerodynamicJump` functions, and unit
  helpers for moments of inertia and revolutions per minute.

### Changed

- Zeroing and lead now stop when the miss is within max(1e-9 m, 1e-9 × distance) (about 1e-9 rad) instead of a fixed 1e-9 m, so they converge at the default integrator's resolution at long range. Zero-range search is unchanged.

- Breaking: `Integrator::AdaptiveRungeKutta4` now holds an
  `AdaptiveTolerances` value (`Integrator::AdaptiveRungeKutta4(tolerances)`)
  instead of named fields. Build it with `AdaptiveTolerances::default()`
  and `with_relative`, `with_position`, `with_velocity` and `with_spin`
  (the new absolute tolerance for the spin rate, default 1e-9 rad/s); read
  it with `relative`, `position`, `velocity` and `spin`. The struct is
  `#[non_exhaustive]`, so later tolerances can be added without breaking
  callers. The defaults are unchanged, and results without spin properties
  are unchanged. With the `serde` feature, the serialized form of the
  adaptive integrator changes accordingly (a nested tolerances object);
  missing tolerance fields take their default values.

## [0.1.0] - 2026-11-29

### Added

- `units` module: length, velocity, mass, time, angle (including MOA,
  milliradians and NATO mils), temperature, pressure, density, acceleration
  and areal density types that store SI values and convert exactly to
  customary units.
- `drag` module: the `DragModel` trait, `ConstantDrag`, and `DragTable` for
  tabulated C_D-versus-Mach curves with shape-preserving monotone cubic
  (default) or linear interpolation. Tables are validated and never
  extrapolated.
- `Error` type for fallible operations.
- `atmosphere` module: the `Atmosphere` trait, `StandardAtmosphere` (U.S.
  Standard Atmosphere, 1976), `ArmyStandardMetro` (site anchored) and
  `UniformAtmosphere`.
- `SiteAtmosphere`: site conditions (station pressure, temperature,
  relative humidity or dew point, CO₂ fraction) with CIPM-2007 moist-air
  density, a standard temperature lapse and hydrostatic pressure above the
  site; construction from a density altitude.
- `trajectory` module: point-mass trajectories with drag, gravity and
  constant wind; adaptive or fixed-step fourth-order Runge–Kutta; exact
  output at requested ranges; ballistic coefficients with velocity bands;
  ballistic coefficient conversion between drag references.
- `Energy` unit type.
- Example program `pistol_trajectory`.
- Shot geometry: line-of-sight angle (inclined fire), cant, lateral sight
  offset and bore windage angle (`Shot::with_line_of_sight_angle`,
  `with_cant`, `with_lateral_sight_offset`, `with_windage`). Elevation and
  sight height are measured from the line of sight and turn with the cant.
- `TrajectoryPoint::horizontal_range`; `range` is the distance along the
  line of sight (equal to the horizontal range for a level line of sight).
- Zeroing: `Shot::zero` (bore elevation and windage that hit a point,
  `ZeroOffset`, `ZeroSolution`) and `Shot::zero_ranges` (where the path
  crosses the line of sight).
- Wind models: the `WindModel` trait (wind, its rate of change along the
  path, and its discontinuities in range), `RangeSegmentedWind` (crossed in
  either direction),
  `HeightProfileWind`, `WindRate`, and `Wind::from_compass` and
  `Wind::from_clock`. `Shot::with_wind` accepts any wind model.
- Moving-target lead: `Shot::lead` and `Lead`.
- `MuzzleVelocity` (muzzle velocity from propellant temperature, linear or
  tabulated) and the `TemperatureSensitivity` unit type.
- Error variants `ZeroNotConverged`, `LeadNotConverged`,
  `WindHeightOutOfRange` and `TemperatureOutOfRange`.
