// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Truing: calibrating a shot's muzzle velocity, ballistic coefficient and
//! drag curve, and the ratio of the lift force to the overturning moment
//! coefficient of a spinning projectile, against observed data.
//!
//! This module is **experimental**: its API may change in a minor release.
//!
//! # Observations and parameters
//!
//! An [`Observation`] is a measurement at a distance along the line of
//! sight: the height of the point of impact above the line of sight, its
//! windage, the projectile's velocity (speed relative to the ground) or its
//! time of flight, each with its standard uncertainty. Observations belong
//! to a [`Configuration`]: the shot (projectile, conditions, aim) they were
//! made with. Several configurations, for example shots at different
//! temperatures or aims, can be fitted together.
//!
//! [`Truing`] selects the parameters θ to fit, shared by all
//! configurations:
//!
//! - the muzzle velocity V₀: the fitted value is the muzzle velocity of the
//!   first configuration, and every other configuration's muzzle velocity
//!   moves by the same amount, so differences between configurations (for
//!   example from powder temperature) are kept;
//! - a ballistic-coefficient scale factor k_C: every band of every
//!   configuration's ballistic coefficient is multiplied by it;
//! - a drag-curve correction: the drag model's coefficient is multiplied by
//!   1 + δ(M), with δ linear between corrections δ_j at chosen Mach knots
//!   ([`CorrectedDrag`]). The knots must span every Mach number flown up to
//!   the last observation: a flight outside them is an error
//!   ([`Error::DragCorrectionOutOfRange`]), never an extrapolation;
//! - one correction of the ratio of the lift force to the overturning
//!   moment coefficient, a windage zero offset and a crosswind of stated
//!   uncertainty for each configuration, for fitting observed windages
//!   (spin drift): see "Truing the spin drift" below.
//!
//! Every trajectory in the fit is a full trajectory of the shot's own model
//! (point mass, modified point mass or six degrees of freedom), computed
//! with the fit's integrator ([`Truing::with_integrator`]), by default the
//! adaptive Runge–Kutta method at relative tolerance 10⁻¹² so that the
//! integration error is far below any measurement uncertainty and does not
//! disturb the numerical derivatives.
//!
//! # Method
//!
//! Weighted nonlinear least squares: θ minimises
//! χ²(θ) = Σ_i ((y_i − f_i(θ))/σ_i)², with y_i the observations, σ_i their
//! uncertainties and f_i the model predictions. The minimisation is the
//! Levenberg–Marquardt method (K. Levenberg, *Q. Appl. Math.* 2 (1944)
//! 164–168; D. W. Marquardt, *J. SIAM* 11 (1963) 431–441). With the
//! weighted residuals r_i = (y_i − f_i)/σ_i and the weighted Jacobian
//! J_ij = (∂f_i/∂θ_j)/σ_i, each step Δ minimises
//! |r − JΔ|² + λ |DΔ|², D = diag(|J_j|) the column norms (Marquardt's
//! scaling). With z = DΔ and the column-scaled Jacobian J_s = J D⁻¹ = UΣVᵀ
//! (one-sided Jacobi singular value decomposition), the minimiser is
//! z = Σ_k v_k σ_k (u_k · r)/(σ_k² + λ). A step that lowers χ² is accepted
//! and λ divided by 10; otherwise (or if a trajectory fails) λ is multiplied
//! by 10 and the step recomputed. λ starts at 10⁻³.
//!
//! The Jacobian is formed by central differences,
//! ∂f/∂θ_j ≈ (f(θ + h_j e_j) − f(θ − h_j e_j))/(2h_j), with h_j = 10⁻⁵ s_j
//! and the parameter scale s_j = |V₀| for the muzzle velocity, |k_C| for
//! the scale factor and |1 + δ_j| for a drag correction (and, for the
//! parameters of "Truing the spin drift", the factor |k| itself, 1 calibre
//! for a shift of the centre of gravity, 1 mrad for the zero offset and
//! 1 m/s for a crosswind). The truncation
//! error is of relative order (h_j/s_j)² = 10⁻¹⁰. The integration error of
//! a prediction f, about the relative tolerance τ times |f|, enters the
//! difference quotient as about τ|f|/h_j, that is a relative error of
//! (τ/10⁻⁵) |f|/(s_j |∂f/∂θ_j|): about 10⁻⁷ divided by the elasticity of the
//! prediction with respect to the parameter at the default τ = 10⁻¹². The
//! integrator's tolerances must therefore be far below the 10⁻⁵ relative
//! difference step; a looser integrator ([`Truing::with_integrator`])
//! degrades the derivatives, the identifiability test and the reported
//! uncertainties accordingly.
//!
//! The iteration has converged when the undamped Gauss–Newton step
//! (λ = 0, Σ_k v_k (u_k · r)/σ_k in scaled form) changes no parameter θ_j by
//! more than the larger of 10⁻¹⁰ s_j and 10⁻³ SE_j (SE_j its standard
//! error with the given uncertainties, scaled by the current
//! s = √(χ²/(n − p)) under [`ObservationUncertainty::RelativeOnly`]): the point is then stationary to
//! within a thousandth of the statistical uncertainty, which is also about
//! the resolution that the differenced Jacobian allows (its relative noise
//! of about 10⁻⁷ moves the Gauss–Newton step by about 10⁻⁷ √n SE_j, more
//! for correlated parameters); with exact data the 10⁻¹⁰ s_j bound applies.
//! That last Gauss–Newton step is then taken if it does not raise χ², so
//! the remaining error is of second order in it. (A test on the damped step
//! would stop early whenever λ is large.) It fails with [`Error::FitNotConverged`]
//! after the iteration limit (default 100 Jacobians), or if 50 successive
//! increases of λ give no step that does not raise χ²; if some trial
//! step failed then with an error other than a model leaving its domain
//! (which only shortens the step), that error is returned instead.
//!
//! # Uncertainty of the fitted parameters
//!
//! At the solution the covariance of θ is (JᵀJ)⁻¹ = D⁻¹ V Σ⁻² Vᵀ D⁻¹, the
//! linearised propagation of the observation uncertainties (W = diag(1/σ²)
//! is folded into J). With [`ObservationUncertainty::Known`] the σ_i are
//! taken as the true standard uncertainties, and two-sided confidence
//! intervals at level 1 − α are θ_j ± z SE_j with z = Φ⁻¹(1 − α/2). With
//! [`ObservationUncertainty::RelativeOnly`] the σ_i are only relative
//! weights: the covariance is scaled by s² = χ²/(n − p) (n observations, p
//! parameters) and the intervals use the Student-t quantile with n − p
//! degrees of freedom. The intervals are those of the linearised model;
//! they are accurate when the uncertainties are small enough that the
//! predictions are close to linear in θ over a few standard errors.
//!
//! # Identifiability
//!
//! The fit refuses, with [`Error::ParametersNotIdentifiable`], parameters the
//! data cannot determine:
//!
//! - fewer observations than parameters (n < p), or n = p when the
//!   uncertainty scale is to be estimated;
//! - a parameter with no effect on any observation (a zero Jacobian column),
//!   for example a drag knot whose neighbouring intervals the flight never
//!   reaches;
//! - parameters whose effects the observations cannot tell apart: the
//!   condition number σ_max/σ_min of the column-scaled Jacobian J_s exceeds
//!   10⁶, for example muzzle velocity and ballistic coefficient fitted to
//!   drops at a single distance. The parameter named is the one with the
//!   largest component in the singular vector of σ_min.
//!
//! These checks are made at the start and at every iteration. The limit of
//! 10⁶ follows from the precision of the differenced Jacobian (about 10⁻⁷
//! relative at the default integrator): a combination of parameters whose
//! singular value is below 10⁻⁶ of the largest is within about ten times
//! that noise and cannot be resolved.
//!
//! With [`ObservationUncertainty::RelativeOnly`] and residuals that are all
//! exactly zero (χ² = 0, possible only for exact data), the estimated
//! uncertainty scale is zero and no interval exists: the fit returns
//! [`Error::InvalidParameter`]. Use known uncertainties for exact data.
//!
//! # Truing the spin drift
//!
//! [`Truing::with_lift_moment_correction`] fits one correction of the
//! aerodynamic coefficients behind the spin drift to observed windages.
//! What follows says what such observations determine, which is little,
//! and what the fit does about everything else that moves a bullet
//! sideways.
//!
//! ## What windage determines
//!
//! In the modified point-mass model (R. L. McCoy, *Modern Exterior
//! Ballistics*, Section 9.7, (9.56) to (9.62)) the lift and Magnus force of
//! the yaw of repose accelerate the projectile by
//!
//! a⃗ = { −(h_L + h_M h_P)(i × G⃗) + [h_M(1 − h_M) − h_L(h_P + h_L)] G⃗_⊥ }
//!   / [(1 − h_M)² + (h_P + h_L)²],
//!
//! with i the unit vector of the velocity relative to the air, G⃗ the
//! non-aerodynamic acceleration that turns the velocity (gravity, Coriolis,
//! a changing wind), G⃗_⊥ its part normal to i, and
//!
//! - h_L = (I_x/(m d²)) (C_Lα/C_Mα) (p_I d/v),
//! - h_M = (I_x/(m d²)) (C_Npα/C_Mα) (p_I d/v)(p d/v),
//! - h_P = (C_Mpα/C_Mα) (p d/v)
//!
//! (axial moment of inertia I_x, mass m, diameter d, spin p, speed v, and
//! p_I = p + Ω⃗·i the spin in an inertial frame, which differs from p by
//! the earth's rate; the first two are the h_L and h_M of (9.61) with p_I
//! in the gyroscopic factor). This is the solution of the
//! yaw of repose equation as [`crate::trajectory`] solves it, written out;
//! the classical yaw of repose has h_M = h_P = 0 and Bradley's h_P = 0. For
//! a rifle bullet h_L is of the order of 10⁻², h_P is of the same order
//! (it can be as large as h_L), and h_M is smaller.
//!
//! The sideways component is the first term: to first order it is h_L
//! alone, and the windage is the integral of
//! (I_x p g/(m d v)) · C_Lα/C_Mα along the flight. Observed windages
//! therefore determine **one factor on (I_x p/(m d)) · C_Lα/C_Mα** and
//! nothing finer:
//!
//! - a factor s on the lift force table and a factor 1/s on the
//!   overturning moment table give the same h_L;
//! - a factor q common to both tables leaves h_L as it is and divides h_M
//!   and h_P by q. The sideways term F = (h_L + h_M h_P)/[(1 − h_M)² +
//!   (h_P + h_L)²] then changes, to first order in the small quantities,
//!   by
//!
//!   d ln F/d ln q = −2 h_M − 2 h_M h_P/h_L + 2 h_P (h_P + h_L).
//!
//!   With the classical yaw of repose this is nothing: the two tables
//!   enter through their ratio alone, and a common factor changes no
//!   trajectory, provided that the projectile has no yaw drag table and
//!   no yaw term of the overturning moment (both read the size of the yaw
//!   of repose, which goes as 1/C_Mα). With the other two forms it is of
//!   the order of h_P², h_P h_L and h_M: for the illustrative bullet of
//!   the next section a common factor of 1.10 raises the drift by 2.2 to
//!   3.0 parts in 10⁴ (Lieske–Reiter) and by 0.7 to 1.0 parts in 10⁴
//!   (Bradley) between 100 m and 800 m, far below any measurement;
//! - a shift of the centre of gravity changes C_Mα, and the axial moment
//!   of inertia, the twist rate and the spin damping (through p) multiply
//!   the same integral.
//!
//! So the fit offers one correction, carried by one table that the caller
//! names ([`LiftMomentCorrection`]): a factor on the lift force table, a
//! factor on the overturning moment table, or a shift of the centre of
//! gravity. Two of them cannot be selected together. The carrier is the
//! caller's attribution, not an identified cause: the fitted value absorbs
//! the errors of everything in that product, and of the twist, the moments
//! of inertia, the spin damping, the Magnus coefficients and the cant,
//! which are taken as given and not fitted. A corrected table reproduces
//! the observed drift better; it is not for that reason a better
//! coefficient. The correction is one number for the whole table, although
//! the observations probe only the Mach numbers flown; nothing is extended
//! beyond the Mach range of the tables.
//!
//! Heights, velocities and times of flight depend on the two tables only
//! through the vertical component above, of the order of h_M and
//! h_L (h_P + h_L) times the drop, and do not make the two coefficients
//! separable in any usable sense. They determine the muzzle velocity and the drag, which can be
//! fitted in the same fit: the windage then uses the fitted flight.
//!
//! For constant coefficients in flat fire (drag coefficient C_D, speed
//! V₀ e^{−kx} with k = ρ S C_D/(2m), spin p₀ e^{Kx} with
//! K = ρ S d² C_lp/(2 I_x) from McCoy (9.60), S = π d²/4) the drift at the
//! range X is, to first order in h_L,
//!
//! z(X) = (I_x p₀ g/(m d V₀³)) (C_Lα/C_Mα) (e^{cX} − 1 − cX)/c²,  c = 3k + K,
//!
//! with a relative error of the order of h_L² and of (g T/v)². The tests of
//! this module compare the model and the fit with it.
//!
//! ## How weak the observations are
//!
//! The spin drift is small next to the other things that move a bullet
//! sideways. For an illustrative .308 inch, 175 grain bullet at 2300 ft/s
//! from a 12 inch twist, with borrowed coefficients, in the standard
//! atmosphere (the `trued_spin_drift` example of the `openballistics-data`
//! crate computes every number of this paragraph), the drift at 800 m is
//! 167 mm. A uniform crosswind of 1 m/s moves the same bullet 500 mm at
//! that range, so the whole drift equals a crosswind of 0.33 m/s. The
//! horizontal Coriolis deflection at latitude 45° is 36 % of the drift.
//! One degree of cant with the sights set for 800 m moves the impact
//! 183 mm. And all of these grow with the range in nearly the way the
//! drift does.
//!
//! Eight windages from 100 m to 800 m, each good to 20 mm, with the wind
//! and the zero known exactly, determine the factor to 8.7 % of itself.
//! Fitting the zero offset as well makes that 28 %. A mean crosswind known
//! to 0.2 m/s leaves 61 % from one string of shots, and hardly less with
//! more ranges in the string (61.0 % from the windage at 800 m alone,
//! 60.8 % from all eight): the error of the wind is common to the string,
//! and only strings fired in independent wind average it down.
//! [`Truing::expected_precision`] computes these numbers for the caller's
//! own shot, distances and uncertainties before a shot is fired.
//!
//! ## Crosswind
//!
//! A crosswind cannot be fitted freely next to the correction: the two
//! are nearly proportional over the range. With
//! [`Truing::with_crosswind_uncertainty`] the mean crosswind of a
//! configuration is known to a stated standard uncertainty σ_w: a uniform
//! crosswind w is added to the wind of that shot and fitted, and the fit
//! gains the observation "w = 0 ± σ_w", one more row (0 − w)/σ_w of the
//! residuals ([`TruingResult::prior_residuals`]), whose derivative is
//! exact and is not differenced: the prediction of that row is w itself,
//! so its entry in the weighted Jacobian is 1/σ_w in the column of w and 0
//! elsewhere. The number of observations and the number of parameters both
//! rise by one, so the degrees of freedom are unchanged.
//!
//! For a model linear in the parameters this is generalised least squares
//! on the other parameters with the covariance Σ = diag(σ_i²) + σ_w² j jᵀ
//! of the observations of that configuration, j_i = ∂f_i/∂w: minimising
//! (r − j w)ᵀ diag(σ_i⁻²)(r − j w) + w²/σ_w² over w for a residual vector
//! r gives rᵀ [diag(σ_i⁻²) − diag(σ_i⁻²) j jᵀ diag(σ_i⁻²)/(σ_w⁻² +
//! jᵀ diag(σ_i⁻²) j)] r, and the matrix in brackets is Σ⁻¹ (the
//! Sherman–Morrison formula). The wind error is thus an error common to
//! all windages of the string, in proportion to the wind's effect at each
//! distance.
//!
//! The model is an error of the wind that is constant along the path and
//! over the string. A wind that varies along the range has another effect
//! and is not represented. Without a stated uncertainty the fit takes the
//! wind of the shot as exact, and its standard errors contain no error of
//! the wind at all. A crosswind uncertainty needs
//! [`ObservationUncertainty::Known`]: an absolute standard deviation
//! cannot be combined with uncertainties whose scale is estimated.
//!
//! ## Zero offset, earth rotation, cant
//!
//! [`Truing::with_windage_offset`] fits one windage angle shared by all
//! configurations. Its effect is proportional to the distance and the
//! drift grows faster than the square of it, so the two are separated by
//! the curvature over the span of distances, at a cost (a factor of about
//! three in the standard error of the correction in the example above).
//! Without it the windage zero of every shot is taken as exact; giving
//! the zeroing itself as a windage observation and fitting the offset is
//! the sounder use.
//!
//! One windage alone, without the offset, is accepted: one observation
//! determines one factor. No degree of freedom is left, so χ² is zero
//! whatever the observation and nothing in the result can reveal a
//! misfit, a wrong zero or a wrong wind.
//!
//! The horizontal Coriolis deflection is a large part of the drift, so a
//! fit of the correction requires [`Shot::with_earth_rotation`] on every
//! shot, unless the caller switches the requirement off ([`Truing::with_earth_rotation_required`]).
//!
//! The cant of each shot is used as given. A cant error with one sight
//! setting moves the impact in proportion to the distance and is absorbed
//! by the zero offset; with the elevation set anew for each distance it
//! grows like the drop and is inside the fitted correction. Describe each
//! sight setting as its own configuration.
//!
//! ## What is refused
//!
//! In addition to the refusals above, a fit of the correction returns
//! [`Error::ParametersNotIdentifiable`] for the correction when
//!
//! - its confidence interval reaches a coefficient of zero: a lower end of
//!   a scale factor that is not positive, or a shifted overturning moment
//!   table that changes sign or reaches zero between the two ends of the
//!   interval of the shift. The observations then do not establish the
//!   sign of the effect at the stated level, and the linearised interval
//!   has no meaning;
//! - the iteration is driven to an end of the domain of the correction
//!   and cannot converge inside it. The domain is a scale factor above
//!   zero, a shift that leaves every value of the overturning moment
//!   table its sign, and a projectile that stays gyroscopically stable
//!   where the model needs it to be; trial steps that leave it are
//!   shortened like those that leave the domain of any model. A
//!   shortened step is ordinary on the way to a good fit and is no reason
//!   for a refusal: one is given only when the estimate has itself
//!   arrived at an end of the domain, or when a difference step of the
//!   Jacobian about the estimate makes the projectile unstable (the
//!   commonest case). A fit that only reaches the iteration limit, or
//!   from whose estimate no step can be taken, returns
//!   [`Error::FitNotConverged`] (or the error of the last trial), so
//!   with a limit below the default the cases below can end that way
//!   first. The reason given in the error is one of these, and each
//!   states where the least-squares estimate is and no more:
//!   - the estimate is at a coefficient of zero: a factor on the lift
//!     force table has arrived at zero (10⁻¹⁰ or below). Least squares
//!     then asks for a drift of the sign opposite to the model's, or for
//!     none, after any fitted zero offset and crosswind. Mirrored
//!     windages end here, and the reason names the hand of the twist and
//!     the sign of windage (positive to the right), the first things to
//!     check; but windages whose uncertainty is comparable to the drift
//!     itself can end here too, by chance, although the model without a
//!     correction fits them, and the reason says that as well. With a
//!     correction of the overturning moment such observations end at the
//!     limit of stability instead (a larger moment coefficient makes the
//!     drift smaller, never negative), and are recognised there by one
//!     linear step for the factor on the drift that they ask for, which
//!     is not positive; the reason says the same two things;
//!   - the estimate of a correction of the overturning moment is where a
//!     value of the corrected table is zero (a factor of 10⁻¹⁰ or below,
//!     or a shift that takes a value to within 10⁻¹⁰ of zero), or the
//!     estimate of any correction has grown beyond any bound (10¹⁰):
//!     each with a reason that states just that;
//!   - the correction makes the projectile gyroscopically unstable
//!     ([`Error::GyroscopicallyUnstable`] in a difference step of the
//!     Jacobian about the estimate). The drift goes
//!     as 1/C_Mα and so does the gyroscopic stability factor S_g, so a
//!     drift below the fraction 1/S_g of the model's (with the smallest
//!     S_g along the flight) cannot be put on the overturning moment
//!     table, by a factor or by a shift of the centre of gravity, however
//!     well the observations determine it. The reason states what holds
//!     at the step that stops the fit, and no more: the projectile of
//!     that step is unstable with the correction and stable with the
//!     correction at its neutral value (the factor 1, the shift 0) and
//!     the other parameters as they are in the step. That is the rule by
//!     which this reason is given, and it is given only for a correction
//!     carried by the overturning moment. It includes a projectile which
//!     the correction and another fitted parameter make unstable together
//!     and neither alone. A projectile that is unstable with the neutral
//!     correction too (a fitted muzzle velocity that takes it to Mach
//!     numbers where the table makes it unstable, say) is not the
//!     correction's doing, whatever carries the correction: the fit then
//!     goes on as a fit without a correction does, and if it cannot,
//!     returns [`Error::GyroscopicallyUnstable`] as it is. Which step
//!     stops a fit of several parameters depends on the path of the
//!     iteration, so the same observations can end in either of the two.
//!
//!     The reason also says that the lift force coefficient does not
//!     enter the gyroscopic stability factor. That is a property of
//!     S_g (McCoy (10.85) has no lift force in it), not a statement that
//!     a fit with that carrier succeeds: when other parameters are fitted
//!     too, such a fit can meet the limit of stability through them (a
//!     muzzle velocity that the heights pull to where the projectile is
//!     unstable).
//!
//! What a factor k on the lift force table can reach is limited as well,
//! on the side of a larger drift. It puts k h_L in the place of h_L in
//! the sideways term F above. Without the Magnus terms that is
//! k h_L/(1 + k² h_L²): proportional to k only while k h_L is small,
//! largest at k h_L = 1, where it is 1/2, against h_L/(1 + h_L²) for the
//! model. So the drift can be made smaller without limit, and larger by
//! at most the multiple (1 + h_L²)/(2 h_L), some tens for the h_L of a
//! rifle bullet; and for a large factor the windage is no longer
//! proportional to it (windages 20 times the model's ask for a factor
//! above 20). With the Magnus terms the maximum is near k h_L = 1 in the
//! same way. A yaw of repose of that size is far outside the linear
//! theory in any case. Observations beyond the reach of the carrier give
//! either a result with a very large χ² (the best fit is at the maximum,
//! where the derivative with respect to the factor vanishes, and misses
//! the observations) or [`Error::FitNotConverged`].
//!
//! A shift of the centre of gravity has one more refusal, with an error
//! of its own, [`Error::CorrectionLimitedByTable`]. The domain of the
//! shift is the whole table: every value C_Mα + Δ C_Nα must keep the sign
//! of C_Mα, also at Mach numbers that no shot of the fit flies. The
//! error is given when the shift that the observations ask for, or an
//! end of the confidence interval of the fitted shift, is stopped by such
//! a value while the shifted table keeps its sign over the Mach numbers
//! flown; it gives the Mach number of the value that reaches zero first
//! and says which of the two reached it. The Mach numbers flown are taken,
//! for each shot and the table of that shot, as the interval spanned by
//! the Mach numbers of the shot at the muzzle and at the observation
//! distances, with the parameters of the estimate: a value named in the
//! error is outside that interval for every shot whose table it stops,
//! and a shot with another table may fly that Mach number.
//! A Mach number that a projectile has only between two of those points
//! and outside the interval they span (past the apex of a high-angle
//! shot) is not counted as flown. A scale factor has no condition on
//! values of its table that are not flown.
//!
//! A shift driven toward a zero of a value that a shot does fly is
//! refused too, in one of two ways: with the reason of a value of the
//! corrected table at zero if the estimate arrives there (the shifted
//! value within 10⁻¹⁰ of the value itself), and otherwise, when the
//! iteration limit is reached first, with [`Error::FitNotConverged`].
//!
//! A correction and a zero offset fitted to windages at one distance are
//! refused by the condition number, as are any parameters the data cannot
//! tell apart. A span of distances too short for the precision of the
//! windages is not: it gives an interval that reaches zero and is refused
//! by the first rule. There is no prior on the correction and no result
//! that is merely flagged.
//!
//! ## The corrected projectile
//!
//! [`TruingResult::corrected_spin_properties`] returns the spin properties
//! with the corrected table. The table keeps its origin (a borrowed table
//! is still borrowed, an estimated one still estimated) and is marked
//! [fitted](crate::stability::CoefficientTable::is_fitted) in addition,
//! and the results computed with it carry that record
//! ([`CoefficientOrigins::fitted`](crate::stability::CoefficientOrigins::fitted)).
//! [`TruingResult::coefficient_uncertainties`] gives the fit's uncertainty
//! of the correction as a term for [`crate::uncertainty`].
//!
//! ## Limits
//!
//! - One number is fitted. There is no correction that depends on the
//!   Mach number, none of the spin damping or Magnus coefficients, and no
//!   fit of the cant, the twist or the moments of inertia.
//! - The standard error is that of the linearised model at the solution,
//!   conditional on everything that is not fitted being exact. With the
//!   overturning moment as the carrier the windage is linear in 1/k and
//!   not in k; for an interval wider than a few tenths of k the linear
//!   interval is only indicative.
//! - The limits of the trajectory model hold. The six-degrees-of-freedom
//!   model is accepted with the same single correction; its transient
//!   motion depends on the launch disturbance that the caller gives, and
//!   an error there goes into the correction and the offset.
//! - An error of the latitude or of the azimuth, and a wind that varies
//!   along the range, are not modelled.
//!
//! # Example
//!
//! ```
//! use openballistics::atmosphere::StandardAtmosphere;
//! use openballistics::drag::ConstantDrag;
//! use openballistics::trajectory::{BallisticCoefficient, Projectile, Shot};
//! use openballistics::truing::{Configuration, Observation, Truing};
//! use openballistics::units::{ArealDensity, Length, Velocity};
//!
//! let projectile = Projectile::new(
//!     ConstantDrag::new(0.3)?,
//!     BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(300.0))?,
//! );
//! let shot = Shot::new(projectile, StandardAtmosphere::new(), Velocity::from_meters_per_second(800.0));
//! // Chronograph readings at 50 m and 250 m, ±1 m/s.
//! let observations = [
//!     Observation::velocity(Length::from_meters(50.0), Velocity::from_meters_per_second(781.0), Velocity::from_meters_per_second(1.0)),
//!     Observation::velocity(Length::from_meters(250.0), Velocity::from_meters_per_second(712.0), Velocity::from_meters_per_second(1.0)),
//! ];
//! let fit = Truing::new()
//!     .with_muzzle_velocity(true)
//!     .with_ballistic_coefficient_scale(true)
//!     .fit(&[Configuration::new(&shot, &observations)])?;
//! let v0 = fit.muzzle_velocity().unwrap();
//! let k = fit.ballistic_coefficient_scale().unwrap();
//! assert!((v0.value.meters_per_second() - 800.0).abs() < 20.0);
//! assert!(k.lower < k.value && k.value < k.upper);
//! # Ok::<(), openballistics::Error>(())
//! ```

#[cfg(test)]
use alloc::vec;
use alloc::vec::Vec;

use crate::atmosphere::Atmosphere;
use crate::drag::{CorrectedDrag, DragModel};
use crate::error::Error;
#[cfg(test)]
use crate::statistics::dot;
use crate::trajectory::{
    AdaptiveTolerances, BallisticCoefficient, Integrator, Shot, TrajectoryPoint, WindModel,
};
use crate::units::{Angle, AngularVelocity, Length, Time, Velocity};

mod correction;
mod problem;

pub use correction::{ExpectedPrecision, LiftMomentCorrection, ParameterStandardError};
use problem::Problem;

/// A measured quantity with its standard uncertainty.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Measurement {
    /// Height of the projectile above the line of sight
    /// ([`TrajectoryPoint::height_above_line_of_sight`]).
    Height {
        /// The measured height.
        value: Length,
        /// Its standard uncertainty.
        uncertainty: Length,
    },
    /// Windage: displacement to the right of the line of sight
    /// ([`TrajectoryPoint::windage`]).
    Windage {
        /// The measured windage.
        value: Length,
        /// Its standard uncertainty.
        uncertainty: Length,
    },
    /// Speed relative to the ground ([`TrajectoryPoint::velocity`]).
    Velocity {
        /// The measured speed.
        value: Velocity,
        /// Its standard uncertainty.
        uncertainty: Velocity,
    },
    /// Time of flight from the muzzle ([`TrajectoryPoint::time`]).
    TimeOfFlight {
        /// The measured time.
        value: Time,
        /// Its standard uncertainty.
        uncertainty: Time,
    },
}

impl Measurement {
    /// (value, uncertainty) in SI units.
    fn si(&self) -> (f64, f64) {
        match *self {
            Self::Height { value, uncertainty } | Self::Windage { value, uncertainty } => {
                (value.meters(), uncertainty.meters())
            }
            Self::Velocity { value, uncertainty } => {
                (value.meters_per_second(), uncertainty.meters_per_second())
            }
            Self::TimeOfFlight { value, uncertainty } => (value.seconds(), uncertainty.seconds()),
        }
    }

    /// The predicted value at a trajectory point, SI units.
    fn predicted(&self, point: &TrajectoryPoint) -> f64 {
        match self {
            Self::Height { .. } => point.height_above_line_of_sight.meters(),
            Self::Windage { .. } => point.windage.meters(),
            Self::Velocity { .. } => point.velocity.meters_per_second(),
            Self::TimeOfFlight { .. } => point.time.seconds(),
        }
    }
}

/// A measurement at a distance along the line of sight.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Observation {
    /// Distance along the line of sight (as in [`Shot::trajectory`]).
    pub distance: Length,
    /// What was measured there.
    pub measurement: Measurement,
}

impl Observation {
    /// An observation of `measurement` at `distance`.
    #[must_use]
    pub fn new(distance: Length, measurement: Measurement) -> Self {
        Self {
            distance,
            measurement,
        }
    }

    /// A height above the line of sight with its uncertainty.
    #[must_use]
    pub fn height(distance: Length, value: Length, uncertainty: Length) -> Self {
        Self::new(distance, Measurement::Height { value, uncertainty })
    }

    /// A windage with its uncertainty.
    #[must_use]
    pub fn windage(distance: Length, value: Length, uncertainty: Length) -> Self {
        Self::new(distance, Measurement::Windage { value, uncertainty })
    }

    /// A velocity with its uncertainty.
    #[must_use]
    pub fn velocity(distance: Length, value: Velocity, uncertainty: Velocity) -> Self {
        Self::new(distance, Measurement::Velocity { value, uncertainty })
    }

    /// A time of flight with its uncertainty.
    #[must_use]
    pub fn time_of_flight(distance: Length, value: Time, uncertainty: Time) -> Self {
        Self::new(distance, Measurement::TimeOfFlight { value, uncertainty })
    }
}

/// A shot and the observations made with it.
#[derive(Debug)]
pub struct Configuration<'a, D, A, W> {
    /// The shot, with its nominal muzzle velocity and ballistic coefficient
    /// (the starting point of the fit).
    pub shot: &'a Shot<D, A, W>,
    /// The observations.
    pub observations: &'a [Observation],
}

impl<D, A, W> Clone for Configuration<'_, D, A, W> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<D, A, W> Copy for Configuration<'_, D, A, W> {}

impl<'a, D, A, W> Configuration<'a, D, A, W> {
    /// A configuration of `shot` with `observations`.
    #[must_use]
    pub fn new(shot: &'a Shot<D, A, W>, observations: &'a [Observation]) -> Self {
        Self { shot, observations }
    }
}

/// How the observation uncertainties are to be interpreted.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum ObservationUncertainty {
    /// The uncertainties are the true standard uncertainties (the default).
    #[default]
    Known,
    /// The uncertainties are relative weights only; their common scale is
    /// estimated from the scatter of the residuals, s² = χ²/(n − p).
    RelativeOnly,
}

/// A fitted parameter.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum Parameter {
    /// The muzzle velocity of the first configuration, m/s.
    MuzzleVelocity,
    /// The ballistic-coefficient scale factor k_C (dimensionless).
    BallisticCoefficientScale,
    /// The drag correction δ (dimensionless) at a Mach knot.
    DragCorrection {
        /// The knot's Mach number.
        mach: f64,
    },
    /// The factor k on every node of the lift force coefficient table
    /// (dimensionless; [`LiftMomentCorrection::LiftForceScale`]).
    LiftForceScale,
    /// The factor k on every node of the overturning moment coefficient
    /// table (dimensionless;
    /// [`LiftMomentCorrection::OverturningMomentScale`]).
    OverturningMomentScale,
    /// The shift Δ of the centre of gravity, in calibres toward the tail
    /// ([`LiftMomentCorrection::CenterOfGravityShift`]).
    CenterOfGravityShift,
    /// The windage zero offset, rad: an angle added to the windage of the
    /// bore of every configuration, positive to the right
    /// ([`Truing::with_windage_offset`]).
    WindageOffset,
    /// The uniform crosswind added to the wind of one configuration, m/s,
    /// positive from left to right
    /// ([`Truing::with_crosswind_uncertainty`]).
    Crosswind {
        /// The index of the configuration.
        configuration: usize,
    },
}

impl Parameter {
    fn name(&self) -> &'static str {
        match self {
            Self::MuzzleVelocity => "muzzle velocity",
            Self::BallisticCoefficientScale => "ballistic coefficient scale",
            Self::DragCorrection { .. } => "drag correction",
            Self::LiftForceScale => "lift force scale",
            Self::OverturningMomentScale => "overturning moment scale",
            Self::CenterOfGravityShift => "centre of gravity shift",
            Self::WindageOffset => "windage offset",
            Self::Crosswind { .. } => "crosswind",
        }
    }

    /// Whether this is the correction of the lift-to-moment ratio.
    fn is_lift_moment_correction(&self) -> bool {
        matches!(
            self,
            Self::LiftForceScale | Self::OverturningMomentScale | Self::CenterOfGravityShift
        )
    }
}

/// An estimate with its standard error and confidence interval.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct Estimate<T> {
    /// The estimate.
    pub value: T,
    /// Its standard error.
    pub standard_error: T,
    /// The lower end of the two-sided confidence interval.
    pub lower: T,
    /// The upper end of the two-sided confidence interval.
    pub upper: T,
}

impl Estimate<f64> {
    fn map<T>(self, f: impl Fn(f64) -> T) -> Estimate<T> {
        Estimate {
            value: f(self.value),
            standard_error: f(self.standard_error),
            lower: f(self.lower),
            upper: f(self.upper),
        }
    }
}

/// The result of a fit.
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub struct TruingResult {
    /// The fitted parameters, in the order of [`TruingResult::estimates`]
    /// and of the rows and columns of [`TruingResult::correlation`]: muzzle
    /// velocity, scale factor, then drag corrections by knot, the
    /// correction of the lift-to-moment ratio, the windage zero offset,
    /// then the crosswinds by configuration, each if fitted.
    pub parameters: Vec<Parameter>,
    /// Estimates in SI units, in the order of `parameters`.
    values: Vec<Estimate<f64>>,
    /// The correlation matrix ρ of the parameters (dimensionless). The
    /// covariance of parameters i and j is ρ_ij SE_i SE_j with the standard
    /// errors of [`TruingResult::estimates`].
    pub correlation: Vec<Vec<f64>>,
    /// χ² at the solution (with the observations' own uncertainties). It
    /// includes the squares of [`prior_residuals`](Self::prior_residuals).
    pub chi_squared: f64,
    /// Degrees of freedom n − p. A crosswind with a stated uncertainty adds
    /// one parameter and one observation (of that crosswind), so it leaves
    /// the number unchanged.
    pub degrees_of_freedom: usize,
    /// The factor s applied to the observation uncertainties: 1 for
    /// [`ObservationUncertainty::Known`], √(χ²/(n − p)) for
    /// [`ObservationUncertainty::RelativeOnly`].
    pub uncertainty_scale: f64,
    /// The confidence level of the intervals.
    pub confidence_level: f64,
    /// Condition number of the column-scaled Jacobian at the solution.
    pub condition_number: f64,
    /// Normalized residuals (y − f)/σ of each observation, by configuration.
    pub residuals: Vec<Vec<f64>>,
    /// The number of Levenberg–Marquardt iterations.
    pub iterations: usize,
    /// The normalized residuals (0 − w)/σ_w of the crosswinds fitted with
    /// a stated uncertainty ([`Truing::with_crosswind_uncertainty`]), in
    /// the order of [`TruingResult::crosswinds`]; empty if there is none.
    #[cfg_attr(feature = "serde", serde(default))]
    pub prior_residuals: Vec<f64>,
    /// The correction of the lift-to-moment ratio that was fitted.
    #[cfg_attr(feature = "serde", serde(default))]
    correction: Option<LiftMomentCorrection>,
}

/// The estimate of one fitted parameter, in its own unit.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum ParameterEstimate {
    /// The muzzle velocity of the first configuration.
    MuzzleVelocity(Estimate<Velocity>),
    /// The ballistic-coefficient scale factor k_C (dimensionless).
    BallisticCoefficientScale(Estimate<f64>),
    /// The drag correction δ (dimensionless) at a Mach knot.
    DragCorrection {
        /// The knot's Mach number.
        mach: f64,
        /// The estimate of δ.
        estimate: Estimate<f64>,
    },
    /// The factor on the lift force coefficient table (dimensionless).
    LiftForceScale(Estimate<f64>),
    /// The factor on the overturning moment coefficient table
    /// (dimensionless).
    OverturningMomentScale(Estimate<f64>),
    /// The shift of the centre of gravity, in calibres toward the tail.
    CenterOfGravityShift(Estimate<f64>),
    /// The windage zero offset, positive to the right.
    WindageOffset(Estimate<Angle>),
    /// The uniform crosswind added to one configuration's wind, positive
    /// from left to right.
    Crosswind {
        /// The index of the configuration.
        configuration: usize,
        /// The estimate of the crosswind.
        estimate: Estimate<Velocity>,
    },
}

impl TruingResult {
    /// The estimate of every fitted parameter, in the order of
    /// [`TruingResult::parameters`].
    #[must_use]
    pub fn estimates(&self) -> Vec<ParameterEstimate> {
        self.parameters
            .iter()
            .zip(&self.values)
            .map(|(p, e)| match *p {
                Parameter::MuzzleVelocity => {
                    ParameterEstimate::MuzzleVelocity(e.map(Velocity::from_meters_per_second))
                }
                Parameter::BallisticCoefficientScale => {
                    ParameterEstimate::BallisticCoefficientScale(*e)
                }
                Parameter::DragCorrection { mach } => {
                    ParameterEstimate::DragCorrection { mach, estimate: *e }
                }
                Parameter::LiftForceScale => ParameterEstimate::LiftForceScale(*e),
                Parameter::OverturningMomentScale => ParameterEstimate::OverturningMomentScale(*e),
                Parameter::CenterOfGravityShift => ParameterEstimate::CenterOfGravityShift(*e),
                Parameter::WindageOffset => {
                    ParameterEstimate::WindageOffset(e.map(Angle::from_radians))
                }
                Parameter::Crosswind { configuration } => ParameterEstimate::Crosswind {
                    configuration,
                    estimate: e.map(Velocity::from_meters_per_second),
                },
            })
            .collect()
    }

    fn find(&self, wanted: impl Fn(&Parameter) -> bool) -> Option<Estimate<f64>> {
        self.parameters
            .iter()
            .zip(&self.values)
            .find(|(p, _)| wanted(p))
            .map(|(_, e)| *e)
    }

    /// The fitted muzzle velocity of the first configuration, if fitted.
    #[must_use]
    pub fn muzzle_velocity(&self) -> Option<Estimate<Velocity>> {
        self.find(|p| matches!(p, Parameter::MuzzleVelocity))
            .map(|e| e.map(Velocity::from_meters_per_second))
    }

    /// The fitted ballistic-coefficient scale factor, if fitted.
    #[must_use]
    pub fn ballistic_coefficient_scale(&self) -> Option<Estimate<f64>> {
        self.find(|p| matches!(p, Parameter::BallisticCoefficientScale))
    }

    /// The fitted drag corrections as `(Mach number, δ)`.
    #[must_use]
    pub fn drag_corrections(&self) -> Vec<(f64, Estimate<f64>)> {
        self.parameters
            .iter()
            .zip(&self.values)
            .filter_map(|(p, e)| match p {
                Parameter::DragCorrection { mach } => Some((*mach, *e)),
                _ => None,
            })
            .collect()
    }

    /// The correction of the lift-to-moment ratio that was fitted, if one
    /// was: the carrier the caller chose
    /// ([`Truing::with_lift_moment_correction`]).
    #[must_use]
    pub fn lift_moment_correction(&self) -> Option<&LiftMomentCorrection> {
        self.correction.as_ref()
    }

    /// The fitted factor on the lift force coefficient table, if fitted
    /// ([`LiftMomentCorrection::LiftForceScale`]).
    #[must_use]
    pub fn lift_force_scale(&self) -> Option<Estimate<f64>> {
        self.find(|p| matches!(p, Parameter::LiftForceScale))
    }

    /// The fitted factor on the overturning moment coefficient table, if
    /// fitted ([`LiftMomentCorrection::OverturningMomentScale`]).
    #[must_use]
    pub fn overturning_moment_scale(&self) -> Option<Estimate<f64>> {
        self.find(|p| matches!(p, Parameter::OverturningMomentScale))
    }

    /// The fitted shift of the centre of gravity in calibres, positive
    /// toward the tail, if fitted
    /// ([`LiftMomentCorrection::CenterOfGravityShift`]).
    #[must_use]
    pub fn center_of_gravity_shift(&self) -> Option<Estimate<f64>> {
        self.find(|p| matches!(p, Parameter::CenterOfGravityShift))
    }

    /// The fitted windage zero offset, positive to the right, if fitted.
    /// If it is a property of the rifle and its sight, add it to the
    /// windage of a shot ([`Shot::with_windage`]).
    #[must_use]
    pub fn windage_offset(&self) -> Option<Estimate<Angle>> {
        self.find(|p| matches!(p, Parameter::WindageOffset))
            .map(|e| e.map(Angle::from_radians))
    }

    /// The fitted crosswinds as `(configuration, crosswind)`, in the order
    /// of the configurations: the uniform crosswind added to the wind of
    /// each configuration that was given a crosswind uncertainty, positive
    /// from left to right.
    #[must_use]
    pub fn crosswinds(&self) -> Vec<(usize, Estimate<Velocity>)> {
        self.parameters
            .iter()
            .zip(&self.values)
            .filter_map(|(p, e)| match p {
                Parameter::Crosswind { configuration } => {
                    Some((*configuration, e.map(Velocity::from_meters_per_second)))
                }
                _ => None,
            })
            .collect()
    }

    /// `ballistic_coefficient` scaled by the fitted factor (unchanged if
    /// the factor was not fitted).
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the scaled value is invalid.
    pub fn ballistic_coefficient(
        &self,
        ballistic_coefficient: &BallisticCoefficient,
    ) -> Result<BallisticCoefficient, Error> {
        match self.ballistic_coefficient_scale() {
            Some(k) => ballistic_coefficient.scaled(k.value),
            None => Ok(ballistic_coefficient.clone()),
        }
    }

    /// `drag` corrected by the fitted drag corrections.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if no drag correction was fitted.
    pub fn corrected_drag<D: DragModel>(&self, drag: D) -> Result<CorrectedDrag<D>, Error> {
        let corrections: Vec<(f64, f64)> = self
            .drag_corrections()
            .iter()
            .map(|(m, e)| (*m, e.value))
            .collect();
        CorrectedDrag::new(drag, &corrections)
    }
}

/// The settings of a fit: which parameters, how the uncertainties are
/// interpreted, the confidence level and the integrator.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Truing {
    muzzle_velocity: bool,
    ballistic_coefficient_scale: bool,
    drag_knots: Vec<f64>,
    uncertainty: ObservationUncertainty,
    confidence_level: f64,
    integrator: Integrator,
    max_iterations: usize,
    correction: Option<LiftMomentCorrection>,
    windage_offset: bool,
    /// `(configuration, standard uncertainty)`, in the order given.
    crosswind_uncertainties: Vec<(usize, Velocity)>,
    earth_rotation_required: bool,
}

impl Default for Truing {
    fn default() -> Self {
        Self::new()
    }
}

/// The default integrator of a fit: adaptive Runge–Kutta at relative
/// tolerance 10⁻¹² and absolute tolerances 10⁻¹² in SI units.
fn tight_integrator() -> Integrator {
    let tolerances = AdaptiveTolerances::default()
        .with_relative(1e-12)
        .with_position(Length::from_meters(1e-12))
        .with_velocity(Velocity::from_meters_per_second(1e-12))
        .with_spin(AngularVelocity::from_radians_per_second(1e-12));
    #[cfg(feature = "six-dof")]
    let tolerances = tolerances
        .with_axis(1e-12)
        .with_angular_momentum(AngularVelocity::from_radians_per_second(1e-12));
    Integrator::AdaptiveRungeKutta4(tolerances)
}

impl Truing {
    /// A fit of no parameters yet, with known uncertainties, 95 %
    /// confidence intervals, the tight default integrator and at most 100
    /// iterations. Select parameters with the `with_*` methods.
    #[must_use]
    pub fn new() -> Self {
        Self {
            muzzle_velocity: false,
            ballistic_coefficient_scale: false,
            drag_knots: Vec::new(),
            uncertainty: ObservationUncertainty::Known,
            confidence_level: 0.95,
            integrator: tight_integrator(),
            max_iterations: 100,
            correction: None,
            windage_offset: false,
            crosswind_uncertainties: Vec::new(),
            earth_rotation_required: true,
        }
    }

    /// Whether to fit the muzzle velocity.
    #[must_use]
    pub fn with_muzzle_velocity(mut self, fit: bool) -> Self {
        self.muzzle_velocity = fit;
        self
    }

    /// Whether to fit the ballistic-coefficient scale factor.
    #[must_use]
    pub fn with_ballistic_coefficient_scale(mut self, fit: bool) -> Self {
        self.ballistic_coefficient_scale = fit;
        self
    }

    /// Fits a drag correction δ_j at each of these Mach knots (at least two,
    /// strictly increasing, spanning every Mach number flown). An empty
    /// list fits none.
    #[must_use]
    pub fn with_drag_correction(mut self, knots: &[f64]) -> Self {
        self.drag_knots = knots.to_vec();
        self
    }

    /// How the observation uncertainties are interpreted (default
    /// [`ObservationUncertainty::Known`]).
    #[must_use]
    pub fn with_observation_uncertainty(mut self, uncertainty: ObservationUncertainty) -> Self {
        self.uncertainty = uncertainty;
        self
    }

    /// The confidence level of the reported intervals, strictly between 0
    /// and 1 (default 0.95).
    #[must_use]
    pub fn with_confidence_level(mut self, level: f64) -> Self {
        self.confidence_level = level;
        self
    }

    /// The integrator used for every trajectory of the fit, replacing each
    /// shot's own (default: adaptive, relative tolerance 10⁻¹²).
    #[must_use]
    pub fn with_integrator(mut self, integrator: Integrator) -> Self {
        self.integrator = integrator;
        self
    }

    /// The largest number of iterations (default 100).
    #[must_use]
    pub fn with_max_iterations(mut self, iterations: usize) -> Self {
        self.max_iterations = iterations;
        self
    }

    /// Fits one correction of the ratio of the lift force coefficient to
    /// the overturning moment coefficient, carried by the table that
    /// `correction` names. A second call replaces the first: the
    /// corrections cannot be combined, because the observations cannot tell
    /// them apart (see [`LiftMomentCorrection`] and the module
    /// documentation).
    ///
    /// The fit then needs, for every configuration, a projectile with spin
    /// properties that hold the carrier's table, a trajectory model that
    /// reads it (the modified point-mass model or six degrees of freedom),
    /// and the rotation of the earth
    /// ([`with_earth_rotation_required`](Self::with_earth_rotation_required)).
    ///
    /// **Experimental.**
    #[must_use]
    pub fn with_lift_moment_correction(mut self, correction: LiftMomentCorrection) -> Self {
        self.correction = Some(correction);
        self
    }

    /// Fits no correction of the lift-to-moment ratio (the default).
    ///
    /// **Experimental.**
    #[must_use]
    pub fn without_lift_moment_correction(mut self) -> Self {
        self.correction = None;
        self
    }

    /// Whether to fit a windage zero offset: one angle, shared by all
    /// configurations, added to the windage of the bore of every shot
    /// (positive to the right; start 0). It stands for a sight zero that is
    /// off in windage, a constant misalignment of the sight and the
    /// horizontal part of a constant jump.
    ///
    /// Its effect on a windage is proportional to the distance, so it is
    /// told from the spin drift (which grows faster than the square of the
    /// distance) only by observations over a span of distances, and it
    /// widens the interval of a correction of the lift-to-moment ratio
    /// fitted with it; observations at one distance cannot separate the
    /// two and are refused. Without it the fit takes the windage zero of
    /// every shot as exact.
    ///
    /// **Experimental.**
    #[must_use]
    pub fn with_windage_offset(mut self, fit: bool) -> Self {
        self.windage_offset = fit;
        self
    }

    /// States that the crosswind of the configuration with index
    /// `configuration` (in the list given to [`fit`](Self::fit)) is known
    /// only to `standard_uncertainty`: a uniform crosswind w, positive from
    /// left to right, is added to that shot's wind and fitted, together
    /// with the observation w = 0 ± `standard_uncertainty`. One uncertainty
    /// per configuration; a crosswind without a stated uncertainty cannot
    /// be fitted.
    ///
    /// The model is an error of the wind that is constant along the path
    /// and over the string of shots of the configuration. A wind that
    /// varies along the range has another effect and is not represented.
    /// Without this, the fit takes the wind of the shot as exact, and the
    /// standard errors it reports contain no error of the wind at all. The
    /// statistics are in the module documentation. It needs known
    /// observation uncertainties ([`ObservationUncertainty::Known`]).
    ///
    /// **Experimental.**
    #[must_use]
    pub fn with_crosswind_uncertainty(
        mut self,
        configuration: usize,
        standard_uncertainty: Velocity,
    ) -> Self {
        self.crosswind_uncertainties
            .push((configuration, standard_uncertainty));
        self
    }

    /// Whether a fit of a correction of the lift-to-moment ratio requires
    /// the rotation of the earth on every shot
    /// ([`Shot::with_earth_rotation`]); default `true`.
    ///
    /// The horizontal Coriolis deflection is a large part of the spin drift
    /// (36 % of it at latitude 45° in the example of the module
    /// documentation) and grows with the distance in nearly the same way,
    /// so a fit of observed windages without it would put
    /// it into the correction without a sign of having done so. Switch the
    /// requirement off only for data that do not contain the deflection,
    /// such as synthetic data computed without the rotation.
    ///
    /// **Experimental.**
    #[must_use]
    pub fn with_earth_rotation_required(mut self, required: bool) -> Self {
        self.earth_rotation_required = required;
        self
    }

    fn parameters(&self) -> Vec<Parameter> {
        let mut parameters = Vec::new();
        if self.muzzle_velocity {
            parameters.push(Parameter::MuzzleVelocity);
        }
        if self.ballistic_coefficient_scale {
            parameters.push(Parameter::BallisticCoefficientScale);
        }
        for &mach in &self.drag_knots {
            parameters.push(Parameter::DragCorrection { mach });
        }
        match &self.correction {
            Some(LiftMomentCorrection::LiftForceScale) => {
                parameters.push(Parameter::LiftForceScale);
            }
            Some(LiftMomentCorrection::OverturningMomentScale) => {
                parameters.push(Parameter::OverturningMomentScale);
            }
            Some(LiftMomentCorrection::CenterOfGravityShift { .. }) => {
                parameters.push(Parameter::CenterOfGravityShift);
            }
            None => {}
        }
        if self.windage_offset {
            parameters.push(Parameter::WindageOffset);
        }
        let mut configurations: Vec<usize> = self
            .crosswind_uncertainties
            .iter()
            .map(|(configuration, _)| *configuration)
            .collect();
        configurations.sort_unstable();
        parameters.extend(
            configurations
                .into_iter()
                .map(|configuration| Parameter::Crosswind { configuration }),
        );
        parameters
    }

    /// Fits the selected parameters to the observations of every
    /// configuration.
    ///
    /// The result is plain numbers and carries no record of where the
    /// coefficient tables of the projectiles come from: read
    /// [`Shot::coefficient_origins`](crate::trajectory::Shot::coefficient_origins)
    /// of each configuration's shot.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] for invalid settings or
    /// observations (no parameter selected, no configuration, a distance
    /// that is not finite and non-negative, a value that is not finite, an
    /// uncertainty that is not finite and positive, fewer than two drag
    /// knots; a crosswind uncertainty that is not finite and positive, that
    /// names no configuration, that is the second for its configuration or
    /// that is given with [`ObservationUncertainty::RelativeOnly`]; a
    /// correction of the lift-to-moment ratio for a shot without the
    /// rotation of the earth, unless that requirement is switched off),
    /// [`Error::MissingProjectileData`] if a correction of the
    /// lift-to-moment ratio is asked for a projectile without spin
    /// properties or without the table that carries it,
    /// [`Error::ParametersNotIdentifiable`] if the data cannot
    /// determine the parameters (see the module documentation),
    /// [`Error::CorrectionLimitedByTable`] if a shift of the centre of
    /// gravity, or an end of its confidence interval, is stopped by a
    /// value of the overturning moment table at a Mach number outside
    /// those, at the muzzle and at the observation distances, of the
    /// shots that use that table,
    /// [`Error::FitNotConverged`] if the iteration does not converge, and any
    /// error of the trajectories at the starting point.
    pub fn fit<D: DragModel, A: Atmosphere, W: WindModel>(
        &self,
        configurations: &[Configuration<'_, D, A, W>],
    ) -> Result<TruingResult, Error> {
        let parameters = self.parameters();
        let problem = Problem::new(self, &parameters, configurations)?;
        problem.solve()
    }

    /// The precision that these configurations can give: the standard
    /// errors and correlations that [`fit`](Self::fit) would report if the
    /// observations equalled the predictions of the shots as given. It is
    /// the linearisation of the fit at its starting point,
    /// (JᵀJ)⁻¹ with the weighted Jacobian J there.
    ///
    /// The observed values do not enter (they must be finite): the
    /// distances, the kinds of the measurements and their uncertainties
    /// do. The uncertainties are taken as given, also with
    /// [`ObservationUncertainty::RelativeOnly`], where the fit would
    /// rescale them by the scatter of the residuals. No trajectory is
    /// fitted, so this can be asked before any shot is fired, to see
    /// whether a planned set of distances and a measuring precision can
    /// determine the parameters, and after a refusal, to see by how much
    /// they fail to.
    ///
    /// It applies the refusals of fewer observations than parameters, of a
    /// parameter without effect and of the condition number, and not the
    /// refusal of a correction whose confidence interval reaches a
    /// coefficient of zero: it exists to show a standard error that is too
    /// large. The standard errors are those at the starting point; where
    /// the fitted values are far from it they differ.
    ///
    /// **Experimental.**
    ///
    /// # Errors
    ///
    /// As for [`fit`](Self::fit), without [`Error::FitNotConverged`].
    pub fn expected_precision<D: DragModel, A: Atmosphere, W: WindModel>(
        &self,
        configurations: &[Configuration<'_, D, A, W>],
    ) -> Result<ExpectedPrecision, Error> {
        let parameters = self.parameters();
        let problem = Problem::new(self, &parameters, configurations)?;
        problem.expected_precision()
    }
}

/// Fits the muzzle velocity and the ballistic-coefficient scale factor to
/// two velocities measured on the same flight: `near` and `far`, each
/// `(distance along the line of sight, speed)`, both with standard
/// uncertainty `uncertainty`. A `near` distance of zero is the muzzle
/// velocity itself. With two observations and two parameters the fit is
/// exact (χ² = 0) and the confidence intervals come from `uncertainty`.
///
/// The shot supplies everything else (drag model, nominal ballistic
/// coefficient, atmosphere, aim); the fitted ballistic coefficient is
/// [`TruingResult::ballistic_coefficient`] of the shot's own.
///
/// # Errors
///
/// As for [`Truing::fit`].
pub fn ballistic_coefficient_from_velocities<D: DragModel, A: Atmosphere, W: WindModel>(
    shot: &Shot<D, A, W>,
    near: (Length, Velocity),
    far: (Length, Velocity),
    uncertainty: Velocity,
) -> Result<TruingResult, Error> {
    let observations = [
        Observation::velocity(near.0, near.1, uncertainty),
        Observation::velocity(far.0, far.1, uncertainty),
    ];
    Truing::new()
        .with_muzzle_velocity(true)
        .with_ballistic_coefficient_scale(true)
        .fit(&[Configuration::new(shot, &observations)])
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use crate::atmosphere::StandardAtmosphere;
    use crate::drag::DragTable;
    use crate::trajectory::Projectile;
    use crate::units::{Angle, ArealDensity};

    /// The numerical derivatives do not depend on the difference step:
    /// steps of 10⁻⁵ and 10⁻⁴ relative give the same Jacobian to well
    /// within the truncation error of the larger step, (10⁻⁴)² relative,
    /// plus the integration noise of the tight integrator, of order
    /// 10⁻¹²/10⁻⁵ relative.
    #[test]
    fn jacobian_does_not_depend_on_the_difference_step() {
        let drag = DragTable::new(&[(0.0, 0.2), (1.0, 0.4), (2.0, 0.3), (3.0, 0.27)]).unwrap();
        let projectile = Projectile::new(
            drag,
            BallisticCoefficient::new(ArealDensity::from_kilograms_per_square_meter(320.0))
                .unwrap(),
        );
        let shot = Shot::new(
            projectile,
            StandardAtmosphere::new(),
            Velocity::from_meters_per_second(820.0),
        )
        .with_elevation(Angle::from_milliradians(3.0));
        let observations = [
            Observation::height(
                Length::from_meters(100.0),
                Length::from_meters(0.0),
                Length::from_meters(0.01),
            ),
            Observation::windage(
                Length::from_meters(200.0),
                Length::from_meters(0.0),
                Length::from_meters(0.01),
            ),
            Observation::velocity(
                Length::from_meters(0.0),
                Velocity::from_meters_per_second(820.0),
                Velocity::from_meters_per_second(1.0),
            ),
            Observation::height(
                Length::from_meters(300.0),
                Length::from_meters(0.0),
                Length::from_meters(0.01),
            ),
            Observation::velocity(
                Length::from_meters(500.0),
                Velocity::from_meters_per_second(600.0),
                Velocity::from_meters_per_second(1.0),
            ),
            Observation::time_of_flight(
                Length::from_meters(600.0),
                Time::from_seconds(1.0),
                Time::from_seconds(0.001),
            ),
        ];
        let truing = Truing::new()
            .with_muzzle_velocity(true)
            .with_ballistic_coefficient_scale(true)
            .with_drag_correction(&[0.5, 1.5, 3.0]);
        let parameters = truing.parameters();
        let configurations = [Configuration::new(&shot, &observations)];
        let problem = Problem::new(&truing, &parameters, &configurations).unwrap();
        let theta = problem.start();
        // With relative uncertainties only, residuals that are all zero
        // give a zero scale estimate: refused instead of NaN correlations.
        let relative = truing
            .clone()
            .with_observation_uncertainty(ObservationUncertainty::RelativeOnly);
        let exact = Problem::new(&relative, &parameters, &configurations).unwrap();
        let zeros = vec![0.0; observations.len()];
        assert!(matches!(
            exact.report(&theta[..], &zeros, 0.0, 1),
            Err(Error::InvalidParameter { .. })
        ));
        let fine = problem.jacobian(&theta, 1e-5).unwrap();
        let coarse = problem.jacobian(&theta, 1e-4).unwrap();
        for (a, b) in fine.iter().zip(&coarse) {
            let norm = dot(a, a).sqrt();
            for (x, y) in a.iter().zip(b) {
                assert!(
                    (x - y).abs() <= 1e-6 * norm,
                    "derivative {x} with step 1e-5, {y} with 1e-4"
                );
            }
        }
    }
}
