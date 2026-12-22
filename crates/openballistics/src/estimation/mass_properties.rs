// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Mass, centre of gravity and moments of inertia of a body of revolution,
//! computed from its shape and the densities of its parts.
//!
//! # Model
//!
//! The body is axisymmetric about the x axis, with x increasing from the
//! nose to the base. A region is the solid swept by a meridian profile
//! r = f(x) on x_a ≤ x ≤ x_b, {(x, r, φ): 0 ≤ r ≤ f(x)}, with a uniform
//! density ρ. With the mass element dm = ρ r dr dφ dx, integrating over r
//! and φ gives the rigid-body integrals (first principles; ∫₀^f r dr = f²/2,
//! ∫₀^f r³ dr = f⁴/4, ∫₀^2π sin²φ dφ = π):
//!
//! - volume V = π ∫ f² dx and mass m = ρ V;
//! - first moment about x = x₀, M₁ = ρ π ∫ (x − x₀) f² dx, and centre of
//!   gravity x_cg = x₀ + M₁/m;
//! - axial moment of inertia I_x = ∫ r² dm = ρ (π/2) ∫ f⁴ dx;
//! - transverse moment of inertia about an axis through the point x = c of
//!   the axis and perpendicular to it,
//!   I_y(c) = ∫ (r² sin²φ + (x − c)²) dm = ρ π ∫ [f⁴/4 + (x − c)² f²] dx.
//!
//! A [`Body`] is an outer region with inserts of other materials and
//! cavities inside it. Every quantity is linear in the density, so the body
//! is the sum of its regions, each weighted by the difference between its
//! density and that of the material it displaces.
//!
//! # Numerical method
//!
//! Profiles are made of straight segments and circular arcs and are never
//! sampled. Straight segments are integrated by exact polynomial formulas.
//! Circular arcs are integrated in the arc angle by composite 10-point
//! Gauss–Legendre quadrature on panels of at most π/8, where the integrands
//! are trigonometric polynomials of degree at most 5, so the truncation
//! error is far below the rounding error (the bound is derived at
//! `MAX_PANEL` in the source). The transverse moment is integrated directly
//! about the centre of gravity, found in a first pass, so that no
//! parallel-axis term is subtracted.
//!
//! # Accuracy
//!
//! What is claimed is this. For a solid body of ordinary shape (lines, and
//! arcs from a hemisphere to an ogive of any radius however large) the
//! floating-point error of each result is at the level of rounding: the
//! tests hold 1e-14 relative against closed forms and against the defining
//! integrals evaluated independently in 50- and 60-digit arithmetic,
//! including arcs of radius up to 4e11 calibres. Three cases are less
//! accurate, each because the answer itself is that sensitive to the
//! numbers given, not because of the method:
//!
//! - Cavities and thin shells. The result is a difference of integrals,
//!   and its relative error grows as the ratio of the envelope to the
//!   material that is left. A body with less than 1e-12 of its envelope
//!   left is refused.
//! - An arc whose chord is nearly its diameter. Two end points and a
//!   radius R fix the centre at the distance √(R² − c²/4) from the chord
//!   c, a difference that loses accuracy as c approaches 2R: the rounding
//!   of the three given numbers is amplified in the arc's position by
//!   about R/√(R² − c²/4). That is 1e3 when the chord is 1e-6 R short of
//!   the diameter (relative error about 2e-13) and 1e6 when it is 1e-12 R
//!   short (about 7e-11). A chord of exactly 2R, an exact semicircle, is
//!   not affected, nor is a quarter circle given as a tangent ogive.
//! - A translated body. Coordinates x far from zero carry the rounding of
//!   x itself, so a body 1000 lengths from the origin loses about three
//!   digits of its own dimensions before any arithmetic is done.
//!
//! # Limits
//!
//! The results are those of the shape and densities given, to the accuracy
//! stated above, and no better than those inputs: a homogeneous body is
//! only an approximation of a jacketed bullet, and a drawing rarely shows
//! the jacket thickness or the core's exact shape. Bodies that are not axisymmetric are not represented.
//!
//! Results are approximate simulations. Verify them independently before
//! any real-world use.

use alloc::vec::Vec;
use core::f64::consts::{FRAC_PI_2, FRAC_PI_8, PI};

use libm::{atan, atan2, ceil, cos, fabs, hypot, sin, sqrt};

use super::ProjectileGeometry;
use crate::error::Error;
use crate::units::{Density, Length, Mass, MomentOfInertia, Volume};

/// Number of Gauss–Legendre points per panel of an arc.
const QUADRATURE_POINTS: usize = 10;

/// Largest panel width Δθ of the composite quadrature over an arc, radians.
///
/// Truncation bound. On a panel of width h the n-point Gauss–Legendre rule
/// has the error E = γ_n g^(2n)(ξ)/(2n)! with, on [−1, 1],
/// γ_n = 2^(2n+1) (n!)⁴ / ((2n+1) ((2n)!)²) (NIST Digital Library of
/// Mathematical Functions, Eqs. 3.5.19 and 3.5.21). Mapping [−1, 1] onto the
/// panel multiplies the 2n-th derivative by (h/2)^(2n) and the integral by
/// h/2, so
///
/// |E| ≤ h^(2n+1) (n!)⁴ / ((2n+1) ((2n)!)³) · max |g^(2n)|.
///
/// Every integrand here is a trigonometric polynomial g(θ) = Σ c_k e^(ikθ)
/// with |k| ≤ 5 (the radius and the axial coordinate are of degree 1 in θ,
/// the highest products are f⁴ cos θ and (x − c)² f² cos θ), so
/// max |g^(20)| ≤ 5²⁰ Σ|c_k|. With n = 10 and h = π/8:
/// (π/8)²¹ · (10!)⁴ / (21 · (20!)³) · 5²⁰ = 1.6e-25, so the error of one
/// panel is at most 1.63e-25 Σ|c_k|.
///
/// Σ|c_k| against the integral itself. The coefficients are those of
/// products of f = y_c + s R cos θ and x − c = (x_c − c) + R sin θ, so
/// Σ|c_k| can exceed the integral by powers of R/r (r the radius of the
/// body on the panel) when the centre is far from the axis. That ratio is
/// bounded on a full panel by geometry alone: on a panel of width h the
/// radius f varies by at least R (1 − cos(h/2)) between its extremes (the
/// least variation is for a panel centred on θ = 0, between either end
/// and the middle), and f is never negative, so the largest radius on the
/// panel is at least R (1 − cos(π/16)) = R/52 for h = π/8. With R/r ≤ 52 the factor Σ|c_k|/∫ is at most of the
/// order 52⁵ ≈ 4e8 for the fifth-degree integrands, and the relative
/// truncation error at most of the order 1.63e-25 · 4e8 < 1e-16. That
/// bound is not approached: it needs a full panel whose radius is R/52
/// only at one end. An arc that subtends less than a full panel (every
/// slender ogive: R/r large means a small angle) is integrated on one
/// panel of its own width h, and the bound falls as h²¹ while Σ|c_k|/∫
/// grows no faster than (R/r)⁵ ∝ h⁻¹⁰. The unit tests confirm it: a
/// 20-point rule and halved panels change the results by a few units in
/// the last place.
const MAX_PANEL: f64 = FRAC_PI_8;

/// Tolerance, as a fraction of the outer profile's largest radius, by which
/// a region may protrude from the region that must contain it. Surfaces
/// meant to coincide (a tip whose surface is the jacket's own ogive, a core
/// seated on the base) are given by the caller as separately rounded
/// numbers; 1e-12 of the radius is far below any physical dimension and far
/// above the rounding of those numbers.
const NESTING_TOLERANCE: f64 = 1e-12;

/// Slack, in units of the rounding of `f64`, allowed where a condition
/// holds with equality in exact arithmetic (a semicircular arc whose chord
/// is exactly its diameter, a quarter circle that starts exactly
/// perpendicular to the axis).
const ROUNDING_SLACK: f64 = 8.0 * f64::EPSILON;

/// Smallest fraction that the body's mass (and each moment of inertia) may
/// be of the sum of the magnitudes of the terms added and subtracted to
/// form it. The material left after the cavities are subtracted is a
/// difference of integrals, each carrying a relative rounding error of
/// about 1e-16; below this fraction fewer than four significant digits
/// would be left, and a body that is all cavity would pass as one with a
/// positive mass of rounding noise.
const MIN_MATERIAL_FRACTION: f64 = 1e-12;

fn invalid(parameter: &'static str, value: f64, expected: &'static str) -> Error {
    Error::InvalidParameter {
        parameter,
        value,
        expected,
    }
}

/// The side to which a circular-arc segment of a [`Profile`] bulges.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
pub enum Curvature {
    /// The arc bulges away from the axis, like an ogive: its centre is on
    /// the axis side of its chord.
    Convex,
    /// The arc bulges toward the axis, like a flare or a fillet: its centre
    /// is on the side of its chord away from the axis.
    Concave,
}

/// One segment of a [`Profile`]. It starts where the previous segment ended
/// (or at the profile's start point) and ends at the point it names.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "serde", derive(serde::Serialize, serde::Deserialize))]
#[non_exhaustive]
pub enum ProfileSegment {
    /// A straight line to the point (`x`, `radius`): a cylinder or a cone
    /// frustum, or, with `x` unchanged, a step (a flat annular face).
    Line {
        /// Axial coordinate of the end point.
        x: Length,
        /// Radius of the profile at the end point.
        radius: Length,
    },
    /// A circular arc of radius `arc_radius` to the point (`x`, `radius`).
    Arc {
        /// Axial coordinate of the end point.
        x: Length,
        /// Radius of the profile at the end point.
        radius: Length,
        /// Radius of the arc itself.
        arc_radius: Length,
        /// The side to which the arc bulges.
        curvature: Curvature,
    },
}

/// A circle carrying an arc of a profile, with the point of it where the
/// arc as given starts. With θ the angle at the centre measured from the
/// direction perpendicular to the axis,
///
/// x = x_c + R sin θ,  f = y_c + s R cos θ,  dx = R cos θ dθ,
///
/// with s = +1 for a convex arc and −1 for a concave one, and θ within
/// [−π/2, π/2] so that f is single-valued in x.
///
/// The arc is parameterised by v = θ − θ_m, the angle from the middle of
/// the arc as given, which runs from −β to β (β the half-angle the arc
/// subtends). θ_m and β are the primary quantities, each computed to full
/// relative accuracy from the chord (see [`arc_piece`]); the end angles
/// θ_m ± β are never formed and subtracted. For a nearly straight arc
/// β ≪ |θ_m|, and a span formed as (θ_m + β) − (θ_m − β) would carry the
/// rounding of θ_m, a relative error of about ε|θ_m|/β that every
/// integral over the arc would inherit.
///
/// The position is evaluated from the anchor point (x₀, r₀), at v = v₀, by
/// the product forms (sum-to-product identities)
///
/// x − x₀ = R (sin θ − sin θ₀) = 2R cos(θ_m + (v + v₀)/2) sin((v − v₀)/2),
/// f − r₀ = s R (cos θ − cos θ₀) = −2 s R sin(θ_m + (v + v₀)/2) sin((v − v₀)/2),
///
/// never from the centre: for a slender ogive y_c ≈ −R, and y_c + R cos θ
/// would lose log₁₀(R/r) digits. The angle differences v − v₀ are between
/// quantities of the size of β, so they keep their relative accuracy.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Circle {
    x0: f64,
    r0: f64,
    /// θ_m, the angle at the middle of the arc as given.
    mid: f64,
    /// The anchor's parameter, −β.
    v0: f64,
    radius: f64,
    sign: f64,
}

impl Circle {
    /// (x − x₀, f) at the parameter v.
    fn point(&self, v: f64) -> (f64, f64) {
        let chord = 2.0 * self.radius * sin(0.5 * (v - self.v0));
        let angle = self.mid + 0.5 * (v + self.v0);
        (chord * cos(angle), self.r0 - self.sign * chord * sin(angle))
    }

    /// The parameter v and the radius f at the axial coordinate x, worked
    /// from a known point of the arc (x_e, r_e) at the parameter v_e.
    ///
    /// With d = (x − x_e)/R, S = sin θ_e and C = cos θ_e:
    /// sin θ = S + d, so cos²θ = C² − d (2S + d) and, θ being within
    /// [−π/2, π/2], cos θ = √(C² − d (2S + d)). Then
    ///
    /// f − r_e = s R (cos θ − C) = −s R d (2S + d)/(cos θ + C),
    /// tan((θ − θ_e)/2) = (sin θ − S)/(cos θ + C) = d/(cos θ + C)
    ///
    /// (the difference of squares and the tangent half-angle identity),
    /// neither of which subtracts nearly equal numbers: the angle from the
    /// known point comes out to full relative accuracy however small it
    /// is, and where the arc is perpendicular to the axis at the known
    /// point (C = 0, S = ±1) the radius is r_e + s R √(|d| (2 − |d|))
    /// exactly as the circle's equation gives it. Forming
    /// asin(S + d) − θ_e instead would cancel S + d against ∓1 there and
    /// lose half the digits. The caller passes the nearer end of the arc,
    /// so that x − x_e is the short distance when x is close to a point
    /// where the arc is perpendicular to the axis.
    fn locate(&self, x_e: f64, r_e: f64, v_e: f64, x: f64) -> (f64, f64) {
        let d = (x - x_e) / self.radius;
        let angle = self.mid + v_e;
        // An end within the rounding slack of ±π/2 is the point where the
        // arc is perpendicular to the axis (a quarter circle or semicircle
        // given by its end points reaches ±π/2 only to rounding). There
        // cos θ_e is taken as exactly 0: the computed 1e-16 would enter
        // the radius as C/√(2|d|), an error of 5e-11 at |d| = 2e-12.
        let (sine, cosine) = if fabs(angle) >= FRAC_PI_2 * (1.0 - ROUNDING_SLACK) {
            (angle.signum(), 0.0)
        } else {
            (sin(angle), cos(angle).max(0.0))
        };
        let product = d * (2.0 * sine + d);
        let cosine_at_x = sqrt((cosine * cosine - product).max(0.0));
        let sum = cosine_at_x + cosine;
        if sum > 0.0 {
            (
                v_e + 2.0 * atan2(d, sum),
                r_e - self.sign * self.radius * product / sum,
            )
        } else {
            (v_e, r_e)
        }
    }

    /// Whether the point where the arc is parallel to the axis (θ = 0) is
    /// strictly inside the part between the parameters v0 and v1. An end
    /// that is itself that point (a tangent ogive's junction) has θ equal
    /// to zero only to rounding; within the slack the apex and the end
    /// differ in radius by R θ²/2 < 2e-30 R, which is nothing.
    fn has_interior_apex(&self, v0: f64, v1: f64) -> bool {
        self.mid + v0 < -ROUNDING_SLACK && self.mid + v1 > ROUNDING_SLACK
    }

    /// Axial coordinate of the centre, x_c = x₀ − R sin θ₀.
    fn center_x(&self) -> f64 {
        self.x0 - self.radius * sin(self.mid + self.v0)
    }

    /// The slope df/dx of the arc at the parameter v.
    ///
    /// With x = x_c + R sin θ and f = y_c + s R cos θ,
    /// df/dx = (−s R sin θ)/(R cos θ) = −s tan θ, θ = θ_m + v. An angle
    /// within the rounding slack of 0 is the point where the arc is
    /// parallel to the axis (the junction of a tangent ogive reaches θ = 0
    /// only to rounding) and gives exactly 0; one within the slack of ±π/2
    /// is the point where the arc is perpendicular to the axis and gives
    /// an infinite slope.
    fn slope(&self, v: f64) -> f64 {
        let angle = self.mid + v;
        if fabs(angle) <= ROUNDING_SLACK {
            0.0
        } else if fabs(angle) >= FRAC_PI_2 * (1.0 - ROUNDING_SLACK) {
            -self.sign * angle.signum() * f64::INFINITY
        } else {
            -self.sign * sin(angle) / cos(angle)
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Curve {
    Line,
    /// An arc of the circle between the parameters `v0` and `v1`, which
    /// belong to the piece's end points (`xa`, `ra`) and (`xb`, `rb`).
    Arc {
        circle: Circle,
        v0: f64,
        v1: f64,
    },
}

/// A part of a profile with positive length on which the radius is one
/// smooth function: a line or an arc from (`xa`, `ra`) to (`xb`, `rb`).
#[derive(Debug, Clone, Copy, PartialEq)]
struct Piece {
    xa: f64,
    ra: f64,
    xb: f64,
    rb: f64,
    curve: Curve,
}

/// The integrals of one piece about the axial reference point c:
/// ∫ f² dx, ∫ (x − c) f² dx, ∫ f⁴ dx and ∫ (x − c)² f² dx.
#[derive(Debug, Clone, Copy, Default)]
struct Integrals {
    f2: f64,
    xf2: f64,
    f4: f64,
    x2f2: f64,
}

impl Piece {
    /// The parameter and the radius of an arc piece at x, worked from the
    /// nearer of the piece's two end points (see [`Circle::locate`]).
    fn locate(&self, circle: &Circle, v0: f64, v1: f64, x: f64) -> (f64, f64) {
        let (v, radius) = if x - self.xa <= self.xb - x {
            circle.locate(self.xa, self.ra, v0, x)
        } else {
            circle.locate(self.xb, self.rb, v1, x)
        };
        (v.clamp(v0, v1), radius)
    }

    /// The radius at x, for xa ≤ x ≤ xb. The end points are returned
    /// exactly as given.
    ///
    /// On an arc the radius is found from the nearer end point by a form
    /// without cancellation, so its absolute error is a few rounding
    /// errors of the arc radius R everywhere. Next to an end where the arc
    /// is exactly perpendicular to the axis that is also a rounding-level
    /// relative error (f = √(t (2R − t)) in the distance t from that point
    /// is well conditioned in t). An end within 8 ε π/2 of perpendicular
    /// is taken as exactly perpendicular, which moves the radius by at
    /// most 2.8e-15 R; for an end that is nearly but not exactly
    /// perpendicular, the radius very close to it is therefore known only
    /// to that absolute accuracy. That is the conditioning of the
    /// description itself (two points and a radius), not of the formula.
    #[allow(clippy::float_cmp)]
    fn radius_at(&self, x: f64) -> f64 {
        if x == self.xa {
            return self.ra;
        }
        if x == self.xb {
            return self.rb;
        }
        match self.curve {
            Curve::Line => {
                let t = (x - self.xa) / (self.xb - self.xa);
                self.ra * (1.0 - t) + self.rb * t
            }
            Curve::Arc { circle, v0, v1 } => self.locate(&circle, v0, v1, x).1,
        }
    }

    /// The part of the piece on p ≤ x ≤ q (xa ≤ p < q ≤ xb): the same line
    /// or the same circle, between new end points. The new end parameters
    /// of an arc are each found to full relative accuracy from the nearer
    /// old end, so the span of the part is as accurate as its length.
    #[allow(clippy::float_cmp)]
    fn clipped(&self, p: f64, q: f64) -> Self {
        if p == self.xa && q == self.xb {
            return *self;
        }
        match self.curve {
            Curve::Line => Self {
                xa: p,
                ra: self.radius_at(p),
                xb: q,
                rb: self.radius_at(q),
                curve: Curve::Line,
            },
            Curve::Arc { circle, v0, v1 } => {
                let (start, ra) = if p == self.xa {
                    (v0, self.ra)
                } else {
                    self.locate(&circle, v0, v1, p)
                };
                let (end, rb) = if q == self.xb {
                    (v1, self.rb)
                } else {
                    self.locate(&circle, v0, v1, q)
                };
                Self {
                    xa: p,
                    ra,
                    xb: q,
                    rb,
                    curve: Curve::Arc {
                        circle,
                        v0: start,
                        v1: end.max(start),
                    },
                }
            }
        }
    }

    /// The largest radius on the piece.
    fn max_radius(&self) -> f64 {
        let ends = self.ra.max(self.rb);
        match self.curve {
            // A convex arc is highest where it is parallel to the axis
            // (θ = 0), if that point is on it.
            Curve::Arc { circle, v0, v1 }
                if circle.sign > 0.0 && circle.has_interior_apex(v0, v1) =>
            {
                ends.max(circle.point(-circle.mid).1)
            }
            _ => ends,
        }
    }

    /// The smallest radius on the piece.
    fn min_radius(&self) -> f64 {
        let ends = self.ra.min(self.rb);
        match self.curve {
            // A concave arc is lowest where it is parallel to the axis.
            Curve::Arc { circle, v0, v1 }
                if circle.sign < 0.0 && circle.has_interior_apex(v0, v1) =>
            {
                ends.min(circle.point(-circle.mid).1)
            }
            _ => ends,
        }
    }

    /// The integrals of the piece about x = c.
    fn integrals(&self, c: f64, rule: &GaussLegendre, max_panel: f64) -> Integrals {
        match self.curve {
            Curve::Line => self.line_integrals(c),
            Curve::Arc { circle, v0, v1 } => arc_integrals(&circle, v0, v1, c, rule, max_panel),
        }
    }

    /// Exact integrals of a straight segment (a cone frustum).
    ///
    /// With h = xb − xa, t = (x − xa)/h, p = ra, q = rb and d = xa − c:
    /// f = p (1 − t) + q t and x − c = d + h t, so every integrand is a
    /// polynomial in t of degree at most 4. Using
    /// ∫₀¹ t^m (1 − t)^n dt = m! n!/(m + n + 1)!:
    ///
    /// - ∫₀¹ f² dt = (p² + pq + q²)/3
    /// - ∫₀¹ t f² dt = p²/12 + 2pq/12 + q²/4 = (p² + 2pq + 3q²)/12
    /// - ∫₀¹ t² f² dt = p²/30 + 2pq/20 + q²/5 = (p² + 3pq + 6q²)/30
    /// - ∫₀¹ f⁴ dt = (p⁴ + p³q + p²q² + pq³ + q⁴)/5
    ///   (the geometric sum (q⁵ − p⁵)/(5 (q − p))),
    ///
    /// and ∫ (x − c) f² dx = h [d ∫f² + h ∫t f²],
    /// ∫ (x − c)² f² dx = h [d² ∫f² + 2 d h ∫t f² + h² ∫t² f²]. The offset
    /// enters only through d, the distance from the reference point to the
    /// segment's start, so no large coordinates are subtracted.
    fn line_integrals(&self, c: f64) -> Integrals {
        let h = self.xb - self.xa;
        let d = self.xa - c;
        let (p, q) = (self.ra, self.rb);
        let (p2, pq, q2) = (p * p, p * q, q * q);
        let i0 = (p2 + pq + q2) / 3.0;
        let i1 = (p2 + 2.0 * pq + 3.0 * q2) / 12.0;
        let i2 = (p2 + 3.0 * pq + 6.0 * q2) / 30.0;
        let i4 = (p2 * p2 + p2 * pq + p2 * q2 + pq * q2 + q2 * q2) / 5.0;
        Integrals {
            f2: h * i0,
            xf2: h * (d * i0 + h * i1),
            f4: h * i4,
            x2f2: h * (d * d * i0 + 2.0 * d * h * i1 + h * h * i2),
        }
    }
}

/// The integrals of an arc about x = c, by composite Gauss–Legendre
/// quadrature in the arc angle on panels of width at most `max_panel`.
///
/// With dx = R cos θ dθ the integrands f² cos θ, (x − c) f² cos θ,
/// f⁴ cos θ and (x − c)² f² cos θ are trigonometric polynomials in θ of
/// degree at most 5, entire even where the profile meets the axis at a
/// right angle (df/dx infinite). f² cos θ and f⁴ cos θ are non-negative,
/// so those sums have no cancellation. The truncation error is bounded at
/// [`MAX_PANEL`].
fn arc_integrals(
    circle: &Circle,
    v0: f64,
    v1: f64,
    c: f64,
    rule: &GaussLegendre,
    max_panel: f64,
) -> Integrals {
    // Both ends are of the size of the half-angle β (v0 = −β and v1 = β
    // for a whole arc, when this is exactly 2β), so the difference keeps
    // their relative accuracy.
    let span = v1 - v0;
    if span.is_nan() || span <= 0.0 {
        return Integrals::default();
    }
    let panels = ceil(span / max_panel).max(1.0);
    let width = span / panels;
    let offset = circle.x0 - c;
    let mut sum = Integrals::default();
    let mut panel = 0.0;
    while panel < panels {
        for &(node, weight) in &rule.points {
            // The node's angle within the panel, from [−1, 1].
            let v = v0 + width * (panel + 0.5 * (1.0 + node));
            let (dx, f) = circle.point(v);
            let x = offset + dx;
            // dx/dθ = R cos θ, times the panel's Jacobian width/2.
            let w = weight * 0.5 * width * circle.radius * cos(circle.mid + v);
            let f2 = f * f;
            sum.f2 += w * f2;
            sum.xf2 += w * x * f2;
            sum.f4 += w * f2 * f2;
            sum.x2f2 += w * x * x * f2;
        }
        panel += 1.0;
    }
    sum
}

/// The nodes (on [−1, 1], increasing) and weights of an n-point
/// Gauss–Legendre rule.
#[derive(Debug, Clone, PartialEq)]
struct GaussLegendre {
    points: Vec<(f64, f64)>,
}

/// The orthonormal Legendre polynomial q_n at x and its derivative, with
/// S = Σ_{j<n} q_j(x)² and dS/dx = 2 Σ_{j<n} q_j q′_j.
struct LegendreValues {
    value: f64,
    derivative: f64,
    sum_of_squares: f64,
    sum_derivative: f64,
}

/// Evaluates the orthonormal Legendre polynomials up to degree n at x.
///
/// NIST Digital Library of Mathematical Functions (DLMF), Eq. 3.5.30_5:
/// x q_j = √β_{j+1} q_{j+1} + α_j q_j + √β_j q_{j−1}, with q_{−1} = 0 and
/// q_0 = 1/√h_0; for the Legendre polynomials α_j = 0,
/// β_j = j²/(4j² − 1) and h_0 = 2 (DLMF Table 3.5.17_5). The derivative
/// follows by differentiating the recurrence:
/// √β_{j+1} q′_{j+1} = q_j + x q′_j − √β_j q′_{j−1}.
fn orthonormal_legendre(n: usize, x: f64) -> LegendreValues {
    let mut previous = 0.0;
    let mut current = core::f64::consts::FRAC_1_SQRT_2;
    let mut previous_derivative = 0.0;
    let mut derivative = 0.0;
    let mut sum_of_squares = 0.0;
    let mut sum_derivative = 0.0;
    let mut beta = 0.0;
    let mut j = 0.0;
    for _ in 0..n {
        sum_of_squares += current * current;
        sum_derivative += 2.0 * current * derivative;
        j += 1.0;
        let next_beta = sqrt(j * j / (4.0 * j * j - 1.0));
        let next = (x * current - beta * previous) / next_beta;
        let next_derivative = (current + x * derivative - beta * previous_derivative) / next_beta;
        previous = current;
        current = next;
        previous_derivative = derivative;
        derivative = next_derivative;
        beta = next_beta;
    }
    LegendreValues {
        value: current,
        derivative,
        sum_of_squares,
        sum_derivative,
    }
}

/// The n-point Gauss–Legendre rule on [−1, 1].
///
/// Nodes: the zeros of the Legendre polynomial of degree n (DLMF §3.5(v)),
/// found by Newton's method on the orthonormal polynomial of
/// [`orthonormal_legendre`], safeguarded by bisection inside the bracket of
/// DLMF Eq. 18.16.2 with α = β = 0: the m-th zero in θ = arccos x lies in
/// [(m − ½)π/(n + ½), mπ/(n + ½)]. These brackets do not overlap, so each
/// holds exactly one zero. The zeros are symmetric about 0 (DLMF
/// Eq. 18.2.21), so only the positive ones are computed.
///
/// Weights: DLMF Eq. 3.5.32, w_k = β_0 v_{k,1}², with β_0 = ∫ w dx = 2 and
/// v_k the normalized eigenvector of the Jacobi matrix (Eq. 3.5.31) for the
/// eigenvalue x_k. By the recurrence 3.5.30_5 with q_n(x_k) = 0 that
/// eigenvector is proportional to (q_0(x_k), …, q_{n−1}(x_k)), and
/// q_0² = 1/h_0 = 1/β_0, so w_k = 1/S(x_k) with S = Σ_{j<n} q_j²: a sum of
/// positive terms, with no cancellation.
///
/// The iteration stops when a Newton step no longer changes the node. The
/// stored node x̃ is then the zero rounded to `f64`, but near ±1 the weight
/// varies quickly with x, and S(x̃) would carry that rounding magnified.
/// The zero itself is x̃ + δ with δ = −q_n(x̃)/q′_n(x̃) (one more Newton
/// step, not representable in x̃), so the weight is evaluated there to
/// first order: w_k = 1/(S(x̃) + S′(x̃) δ). The unit tests compare the
/// nodes and weights with DLMF Tables 3.5.2 and 3.5.3.
fn gauss_legendre(n: usize) -> GaussLegendre {
    #[allow(clippy::cast_precision_loss)]
    let count = n as f64;
    let weight_at = |x: f64| {
        let q = orthonormal_legendre(n, x);
        let correction = if q.derivative == 0.0 {
            0.0
        } else {
            -q.value / q.derivative
        };
        1.0 / (q.sum_of_squares + q.sum_derivative * correction)
    };
    let mut positive: Vec<(f64, f64)> = Vec::with_capacity(n / 2 + 1);
    let mut m = 0.0;
    for _ in 0..n / 2 {
        m += 1.0;
        // x = cos θ decreases in θ: the bracket in x is [cos θ_high, cos θ_low].
        let mut low = cos(m * PI / (count + 0.5));
        let mut high = cos((m - 0.5) * PI / (count + 0.5));
        let low_is_positive = orthonormal_legendre(n, low).value > 0.0;
        let mut x = 0.5 * (low + high);
        for _ in 0..100 {
            let q = orthonormal_legendre(n, x);
            if q.value == 0.0 {
                break;
            }
            if (q.value > 0.0) == low_is_positive {
                low = x;
            } else {
                high = x;
            }
            let newton = x - q.value / q.derivative;
            let next = if newton > low && newton < high {
                newton
            } else {
                0.5 * (low + high)
            };
            let step = fabs(next - x);
            x = next;
            if step <= f64::EPSILON * fabs(x) {
                break;
            }
        }
        positive.push((x, weight_at(x)));
    }
    // `positive` is in decreasing order of x (increasing θ).
    let mut points: Vec<(f64, f64)> = positive.iter().map(|&(x, w)| (-x, w)).collect();
    if n % 2 == 1 {
        points.push((0.0, weight_at(0.0)));
    }
    points.extend(positive.iter().rev().copied());
    GaussLegendre { points }
}

/// The meridian profile r = f(x) of a solid of revolution about the x axis.
///
/// A profile is a start point (x₀, r₀) and one or more segments, each
/// running from the end of the previous one to a new point (x, r): straight
/// lines and circular arcs. x increases from the nose to the base and never
/// decreases; a line to the same x with a different radius is a step (a
/// flat annular face, with no volume). Flat end faces are implied at both
/// ends, so a profile that starts at radius 0 has a pointed or rounded
/// nose, and one that starts at a positive radius has a flat tip (a
/// meplat).
///
/// The origin of x is the caller's choice; the centre of gravity is
/// reported in the same coordinate.
///
/// # Example
///
/// A 3-calibre tangent ogive on a 2-calibre cylinder, 7.82 mm in diameter:
///
/// ```
/// use openballistics::estimation::Profile;
/// use openballistics::units::Length;
///
/// let d = Length::from_millimeters(7.82);
/// let profile = Profile::builder(Length::from_meters(0.0), Length::from_meters(0.0))
///     .tangent_ogive_to(3.0 * d, 0.5 * d)
///     .line_to(5.0 * d, 0.5 * d)
///     .build()?;
/// assert_eq!(profile.end_x(), 5.0 * d);
/// assert_eq!(profile.max_radius(), 0.5 * d);
/// # Ok::<(), openballistics::Error>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "ProfileData", into = "ProfileData")
)]
pub struct Profile {
    start_x: f64,
    start_radius: f64,
    end_x: f64,
    end_radius: f64,
    max_radius: f64,
    segments: Vec<ProfileSegment>,
    pieces: Vec<Piece>,
}

/// Builds a [`Profile`] segment by segment. Created by
/// [`Profile::builder`].
///
/// The segments are checked by [`ProfileBuilder::build`], which reports the
/// first invalid one.
#[derive(Debug, Clone)]
pub struct ProfileBuilder {
    start_x: Length,
    start_radius: Length,
    last: (f64, f64),
    segments: Vec<ProfileSegment>,
    error: Option<Error>,
}

impl ProfileBuilder {
    /// Adds a straight segment to the point (`x`, `radius`): a cylinder
    /// (same radius), a cone frustum, or, with `x` equal to the previous
    /// point's, a step in radius.
    #[must_use]
    pub fn line_to(mut self, x: Length, radius: Length) -> Self {
        self.segments.push(ProfileSegment::Line { x, radius });
        self.last = (x.meters(), radius.meters());
        self
    }

    /// Adds a circular arc of radius `arc_radius` to the point (`x`,
    /// `radius`), bulging to the side given by `curvature`.
    ///
    /// The arc is the shorter of the two arcs of that radius through the
    /// two points on the chosen side. `x` must exceed the previous point's,
    /// the chord between the two points must not exceed twice the arc
    /// radius, and the arc must be single-valued in x (it may be
    /// perpendicular to the axis at an end, as a hemispherical nose is at
    /// its tip, but may not turn back).
    ///
    /// Accuracy: two points and a radius are a poor description of an arc
    /// whose chord c is nearly its diameter, because the centre then lies
    /// √(R² − c²/4) from the chord and that difference loses accuracy; the
    /// rounding of the given numbers is amplified in the result by about
    /// R/√(R² − c²/4) (relative error about 2e-13 when the chord is 1e-6 R
    /// short of 2R, 7e-11 when it is 1e-12 R short). A chord of exactly 2R
    /// (a semicircle) is exact. For a rounded nose or base use end points
    /// that make the arc a quarter circle or a semicircle exactly, or
    /// [`tangent_ogive_to`](Self::tangent_ogive_to).
    #[must_use]
    pub fn arc_to(
        mut self,
        x: Length,
        radius: Length,
        arc_radius: Length,
        curvature: Curvature,
    ) -> Self {
        self.segments.push(ProfileSegment::Arc {
            x,
            radius,
            arc_radius,
            curvature,
        });
        self.last = (x.meters(), radius.meters());
        self
    }

    /// Adds the convex arc to the point (`x`, `radius`) whose tangent there
    /// is parallel to the axis: a tangent ogive ending at its junction with
    /// a cylinder.
    ///
    /// `radius` must exceed the previous point's radius, and the rise
    /// δ = radius − previous radius must not exceed the length
    /// L = x − previous x (with δ = L the arc is a quarter circle, as for a
    /// hemispherical nose).
    ///
    /// The arc radius is R = (L² + δ²)/(2δ): the centre lies on the
    /// perpendicular to the axis through the end point, at (x, radius − R),
    /// and its distance to the start point is R, so L² + (δ − R)² = R².
    /// The segment is stored as an [`ProfileSegment::Arc`] of that radius.
    #[must_use]
    pub fn tangent_ogive_to(mut self, x: Length, radius: Length) -> Self {
        let length = x.meters() - self.last.0;
        let rise = radius.meters() - self.last.1;
        let chord = hypot(length, rise);
        let arc_radius = chord * (chord / (2.0 * rise));
        if self.error.is_none() {
            if !(rise > 0.0 && arc_radius.is_finite()) {
                self.error = Some(invalid(
                    "tangent ogive end radius",
                    radius.meters(),
                    "an end radius (m) greater than the radius of the previous point, at a greater x",
                ));
            } else if rise > length * (1.0 + ROUNDING_SLACK) {
                self.error = Some(invalid(
                    "tangent ogive end radius",
                    radius.meters(),
                    "a tangent ogive that rises by no more than its length: the end radius (m) less the previous radius may at most equal the distance along the axis (a quarter circle); beyond that the arc would turn back along the axis",
                ));
            }
        }
        self.arc_to(
            x,
            radius,
            Length::from_meters(arc_radius),
            Curvature::Convex,
        )
    }

    /// Checks the segments and builds the profile.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if a coordinate or radius is not
    /// finite, a radius is negative (including inside a concave arc), x
    /// decreases, a segment neither advances x nor changes the radius, an
    /// arc's radius is not positive or is less than half its chord, an arc
    /// is not single-valued in x, no segment has length, or the radius is
    /// zero everywhere.
    pub fn build(self) -> Result<Profile, Error> {
        if let Some(error) = self.error {
            return Err(error);
        }
        Profile::from_segments(self.start_x, self.start_radius, self.segments)
    }
}

/// The arc from (xa, ra) to (xb, rb) with the given radius and side.
///
/// Derivation. On the circle, with θ_m = (θ_a + θ_b)/2 and
/// Δ = θ_b − θ_a, the sum-to-product identities give
/// x_b − x_a = 2R cos θ_m sin(Δ/2) and r_b − r_a = −2 s R sin θ_m sin(Δ/2).
/// So the chord has the length c = 2R sin(Δ/2) and the direction angle
/// γ = atan2(r_b − r_a, x_b − x_a) = −s θ_m. Hence θ_m = −s γ and
/// Δ/2 = β = arcsin(c/(2R)), which is the centre lying on the
/// perpendicular bisector of the chord at the distance
/// √(R² − (c/2)²) = R cos β from it, on the side fixed by s. Δ ≤ π because
/// the arc is single-valued in x, so it is the shorter arc. β is computed
/// as atan2(c/2, √((R − c/2)(R + c/2))), which is accurate to rounding for
/// every chord. θ_m and β are kept as they are; see [`Circle`].
fn arc_piece(
    xa: f64,
    ra: f64,
    xb: f64,
    rb: f64,
    radius: f64,
    curvature: Curvature,
) -> Result<Piece, Error> {
    if !(radius.is_finite() && radius > 0.0) {
        return Err(invalid(
            "arc radius",
            radius,
            "a finite, positive arc radius (m)",
        ));
    }
    let half_chord = 0.5 * hypot(xb - xa, rb - ra);
    if half_chord > radius * (1.0 + ROUNDING_SLACK) {
        return Err(invalid(
            "arc radius",
            radius,
            "an arc radius (m) of at least half the distance between the arc's end points",
        ));
    }
    let sign = match curvature {
        Curvature::Convex => 1.0,
        Curvature::Concave => -1.0,
    };
    let reach = ((radius - half_chord) * (radius + half_chord)).max(0.0);
    let beta = atan2(half_chord, sqrt(reach));
    let middle = -sign * atan2(rb - ra, xb - xa);
    if fabs(middle) + beta > FRAC_PI_2 * (1.0 + ROUNDING_SLACK) {
        return Err(invalid(
            "arc radius",
            radius,
            "an arc that is single-valued in x: with this radius (m) the arc between its end points would turn back along the axis; use a larger radius or a longer segment",
        ));
    }
    // The ends are at v = ∓β, so the span is exactly 2β. Only where the
    // rounding slack above let an end pass ±π/2 by a few units in the last
    // place is that end moved back onto it.
    let start = (-beta).max(-FRAC_PI_2 - middle);
    let end = beta.min(FRAC_PI_2 - middle);
    let piece = Piece {
        xa,
        ra,
        xb,
        rb,
        curve: Curve::Arc {
            circle: Circle {
                x0: xa,
                r0: ra,
                mid: middle,
                v0: -beta,
                radius,
                sign,
            },
            v0: start,
            v1: end,
        },
    };
    // A concave arc dips toward the axis between its ends.
    if piece.min_radius() < -NESTING_TOLERANCE * ra.max(rb) {
        return Err(invalid(
            "profile radius",
            piece.min_radius(),
            "a radius (m) of at least 0 everywhere: this concave arc crosses the axis between its end points",
        ));
    }
    Ok(piece)
}

impl Profile {
    /// Starts a profile at the point (`x`, `radius`).
    #[must_use]
    pub fn builder(x: Length, radius: Length) -> ProfileBuilder {
        ProfileBuilder {
            start_x: x,
            start_radius: radius,
            last: (x.meters(), radius.meters()),
            segments: Vec::new(),
            error: None,
        }
    }

    fn from_segments(
        start_x: Length,
        start_radius: Length,
        segments: Vec<ProfileSegment>,
    ) -> Result<Self, Error> {
        let check_point = |x: f64, r: f64| -> Result<(), Error> {
            if !x.is_finite() {
                return Err(invalid(
                    "profile coordinate",
                    x,
                    "a finite axial coordinate (m)",
                ));
            }
            if !(r.is_finite() && r >= 0.0) {
                return Err(invalid(
                    "profile radius",
                    r,
                    "a finite radius (m) of at least 0",
                ));
            }
            Ok(())
        };
        let (mut xa, mut ra) = (start_x.meters(), start_radius.meters());
        check_point(xa, ra)?;
        let mut pieces = Vec::with_capacity(segments.len());
        let mut max_radius = ra;
        for segment in &segments {
            let (xb, rb) = match *segment {
                ProfileSegment::Line { x, radius } | ProfileSegment::Arc { x, radius, .. } => {
                    (x.meters(), radius.meters())
                }
            };
            check_point(xb, rb)?;
            if xb < xa {
                return Err(invalid(
                    "profile coordinate",
                    xb,
                    "an axial coordinate (m) not less than the previous point's (x increases from nose to base)",
                ));
            }
            match *segment {
                ProfileSegment::Line { .. } => {
                    #[allow(clippy::float_cmp)]
                    if xb == xa && rb == ra {
                        return Err(invalid(
                            "profile coordinate",
                            xb,
                            "a segment that advances x (m) or, as a step, changes the radius",
                        ));
                    }
                    if xb > xa {
                        pieces.push(Piece {
                            xa,
                            ra,
                            xb,
                            rb,
                            curve: Curve::Line,
                        });
                    }
                }
                ProfileSegment::Arc {
                    arc_radius,
                    curvature,
                    ..
                } => {
                    if xb <= xa {
                        return Err(invalid(
                            "profile coordinate",
                            xb,
                            "an axial coordinate (m) greater than the previous point's for an arc",
                        ));
                    }
                    pieces.push(arc_piece(xa, ra, xb, rb, arc_radius.meters(), curvature)?);
                }
            }
            if let Some(piece) = pieces.last() {
                max_radius = max_radius.max(piece.max_radius());
            }
            max_radius = max_radius.max(rb);
            (xa, ra) = (xb, rb);
        }
        if pieces.is_empty() {
            return Err(invalid(
                "profile length",
                xa - start_x.meters(),
                "at least one segment with a positive length (m)",
            ));
        }
        if !(max_radius > 0.0 && pieces.iter().any(|p| p.max_radius() > 0.0)) {
            return Err(invalid(
                "profile radius",
                max_radius,
                "a radius (m) greater than 0 somewhere along the profile",
            ));
        }
        Ok(Self {
            start_x: start_x.meters(),
            start_radius: start_radius.meters(),
            end_x: xa,
            end_radius: ra,
            max_radius,
            segments,
            pieces,
        })
    }

    /// The profile of the body the drag estimator describes
    /// ([`ProjectileGeometry`]; R. L. McCoy, *"MC DRAG" – A Computer
    /// Program for Estimating the Drag Coefficients of Projectiles*, BRL
    /// Technical Report ARBRL-TR-02293, 1981, input description, p. 25),
    /// with x = 0 at the nose tip.
    ///
    /// The nose runs from (0, d_M/2) to (L_N, 1/2) calibres, followed by a
    /// cylinder and a conical boattail or flare ending at (L_T, d_B/2). The
    /// headshape parameter R_T/R fixes the nose:
    ///
    /// - 0: a cone (a straight line);
    /// - above 0: the convex circular arc through the two end points of the
    ///   nose whose radius R satisfies R_T/R = headshape, where
    ///   R_T = L̂_N² + ¼ calibres and L̂_N is the length of the nose
    ///   extended along the same circle to a sharp point on the axis
    ///   (ARBRL-TR-02293, Eq. 20 and p. 27). Without a meplat L̂_N = L_N and
    ///   R = (L_N² + ¼)/headshape. With a meplat L̂_N depends on R and the
    ///   equation is solved numerically to the resolution of `f64`.
    ///   Headshape 1 is the tangent ogive.
    ///
    /// The profile is the single arc that the report's definition implies
    /// for a nose that is one ogive cut off by its meplat. For a nose made
    /// of several curves (a fuze of one ogive on a shell of another), the
    /// report's inputs describe an equivalent shape for drag, and the
    /// single arc built here is not the actual profile; build such a
    /// profile segment by segment instead.
    ///
    /// The rotating band is not part of the profile.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] if the geometry has a rotating
    /// band (`band_diameter() != 1`), which this profile cannot represent
    /// and does not silently drop, or if no single-valued circular arc has
    /// the requested headshape: for a nose with L_N² < (½ − d_M/2)(½ +
    /// d_M/2) (blunter than a hemisphere cut off by its meplat) the
    /// headshape cannot reach 1.
    pub fn from_geometry(geometry: &ProjectileGeometry) -> Result<Self, Error> {
        #[allow(clippy::float_cmp)]
        if geometry.band_diameter() != 1.0 {
            return Err(invalid(
                "band diameter",
                geometry.band_diameter(),
                "a band diameter of exactly 1 calibre (no rotating band): the band is not part of the profile; add it to the profile explicitly if its mass matters",
            ));
        }
        let d = geometry.reference_diameter().meters();
        let nose = geometry.nose_length();
        let meplat = 0.5 * geometry.meplat_diameter();
        let total = geometry.total_length();
        let boattail = geometry.boattail_length();
        let at = |calibres: f64| Length::from_meters(calibres * d);

        let mut builder = Self::builder(at(0.0), at(meplat));
        builder = if geometry.headshape() == 0.0 {
            builder.line_to(at(nose), at(0.5))
        } else {
            let radius = nose_arc_radius(nose, meplat, geometry.headshape())?;
            builder.arc_to(at(nose), at(0.5), at(radius), Curvature::Convex)
        };
        // `with_boattail` keeps L_BT ≤ L_T − L_N; the maximum guards the
        // last rounding of the subtraction.
        let shoulder = (total - boattail).max(nose);
        if shoulder > nose {
            builder = builder.line_to(at(shoulder), at(0.5));
        }
        if boattail > 0.0 && total > shoulder {
            builder = builder.line_to(at(total), at(0.5 * geometry.base_diameter()));
        }
        builder.build()
    }

    /// Axial coordinate of the start (the nose end).
    #[must_use]
    pub fn start_x(&self) -> Length {
        Length::from_meters(self.start_x)
    }

    /// Radius at the start point (0 for a pointed or rounded nose, the
    /// meplat radius for a flat tip).
    #[must_use]
    pub fn start_radius(&self) -> Length {
        Length::from_meters(self.start_radius)
    }

    /// Axial coordinate of the end (the base end).
    #[must_use]
    pub fn end_x(&self) -> Length {
        Length::from_meters(self.end_x)
    }

    /// Radius at the end point.
    #[must_use]
    pub fn end_radius(&self) -> Length {
        Length::from_meters(self.end_radius)
    }

    /// The length of the profile along the axis.
    #[must_use]
    pub fn length(&self) -> Length {
        Length::from_meters(self.end_x - self.start_x)
    }

    /// The largest radius of the profile.
    #[must_use]
    pub fn max_radius(&self) -> Length {
        Length::from_meters(self.max_radius)
    }

    /// The segments, in order. A tangent ogive appears as the
    /// [`ProfileSegment::Arc`] it was built as.
    #[must_use]
    pub fn segments(&self) -> &[ProfileSegment] {
        &self.segments
    }

    /// The radius of the profile at the axial coordinate `x`, or `None`
    /// outside the profile's range.
    ///
    /// At a step the radius on the base side of the step is returned (the
    /// radius of the last profile point with that x);
    /// [`radius_ahead_of`](Self::radius_ahead_of) returns the nose side.
    /// Away from a step the two are the same.
    ///
    /// On an arc the absolute error is a few rounding errors of the arc
    /// radius. Next to a point where the arc is exactly perpendicular to
    /// the axis (the tip of a hemispherical nose) the relative error is at
    /// rounding level too.
    #[must_use]
    pub fn radius_at(&self, x: Length) -> Option<Length> {
        let x = x.meters();
        #[allow(clippy::float_cmp)]
        if x == self.end_x {
            return Some(Length::from_meters(self.end_radius));
        }
        self.pieces
            .iter()
            .rev()
            .find(|p| p.xa <= x && x <= p.xb)
            .map(|p| Length::from_meters(p.radius_at(x)))
    }

    /// The radius of the profile at the axial coordinate `x` as seen from
    /// the nose side, or `None` outside the profile's range.
    ///
    /// At a step this is the radius on the nose side of the step (the
    /// radius of the first profile point with that x), where
    /// [`radius_at`](Self::radius_at) returns the base side: for a profile
    /// that steps down from 5 mm to 4 mm at x, this returns 5 mm and
    /// `radius_at` returns 4 mm. Away from a step the two are the same.
    #[must_use]
    pub fn radius_ahead_of(&self, x: Length) -> Option<Length> {
        let x = x.meters();
        #[allow(clippy::float_cmp)]
        if x == self.start_x {
            return Some(Length::from_meters(self.start_radius));
        }
        self.pieces
            .iter()
            .find(|p| p.xa <= x && x <= p.xb)
            .map(|p| Length::from_meters(p.radius_at(x)))
    }

    /// The piece covering a ≤ x ≤ b (a < b, between two breakpoints).
    fn piece_over(&self, a: f64, b: f64) -> Option<&Piece> {
        self.pieces.iter().find(|p| p.xa <= a && b <= p.xb)
    }

    /// The parts of the profile with positive length, in order from the
    /// nose, each with its end points, its end slopes and ∫ f² dx over it,
    /// in metres. A step in radius has no length and is not listed: it
    /// shows as two consecutive parts whose radii differ where they meet
    /// (or as a first or last part that does not start or end at the
    /// profile's own start or end radius).
    pub(crate) fn parts(&self) -> Vec<ProfilePart> {
        let rule = gauss_legendre(QUADRATURE_POINTS);
        self.pieces
            .iter()
            .map(|piece| {
                let (start_slope, end_slope, monotone) = match piece.curve {
                    Curve::Line => {
                        let slope = (piece.rb - piece.ra) / (piece.xb - piece.xa);
                        (slope, slope, true)
                    }
                    Curve::Arc { circle, v0, v1 } => (
                        circle.slope(v0),
                        circle.slope(v1),
                        !circle.has_interior_apex(v0, v1),
                    ),
                };
                ProfilePart {
                    start_x: piece.xa,
                    start_radius: piece.ra,
                    end_x: piece.xb,
                    end_radius: piece.rb,
                    straight: matches!(piece.curve, Curve::Line),
                    monotone,
                    start_slope,
                    end_slope,
                    radius_squared_integral: piece.integrals(piece.xa, &rule, MAX_PANEL).f2,
                }
            })
            .collect()
    }
}

/// One part of a [`Profile`] with positive length (a line or an arc), as
/// [`Profile::parts`] gives it. Lengths in metres.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ProfilePart {
    /// Axial coordinate of the start.
    pub(crate) start_x: f64,
    /// Radius at the start.
    pub(crate) start_radius: f64,
    /// Axial coordinate of the end.
    pub(crate) end_x: f64,
    /// Radius at the end.
    pub(crate) end_radius: f64,
    /// Whether the part is a straight line (a cylinder or a cone frustum).
    pub(crate) straight: bool,
    /// Whether the radius has no extremum strictly inside the part (always
    /// true for a line; false for an arc that passes the point where it is
    /// parallel to the axis).
    pub(crate) monotone: bool,
    /// The slope df/dx at the start (see [`Circle::slope`] for an arc).
    pub(crate) start_slope: f64,
    /// The slope df/dx at the end.
    pub(crate) end_slope: f64,
    /// ∫ f² dx over the part, m³: the volume of the solid of revolution
    /// divided by π. Exact for a line; for an arc by the quadrature of
    /// [`arc_integrals`], whose truncation error is below rounding.
    pub(crate) radius_squared_integral: f64,
}

/// The nodes (on [−1, 1], increasing) and weights of the n-point
/// Gauss–Legendre rule of [`gauss_legendre`], for other estimators of this
/// module.
pub(crate) fn gauss_legendre_rule(n: usize) -> Vec<(f64, f64)> {
    gauss_legendre(n).points
}

/// The radius R (calibres) of the convex arc through (0, m) and (L, ½)
/// with headshape h = R_T/R > 0, R_T = L̂² + ¼ (ARBRL-TR-02293, Eq. 20),
/// L̂ being the nose length extended along the circle to the axis.
///
/// Without a meplat (m = 0) the circle already starts on the axis, L̂ = L
/// and R = (L² + ¼)/h.
///
/// With a meplat, in terms of the curvature k = 1/R: let δ = ½ − m,
/// c = √(L² + δ²) the chord and γ = atan2(δ, L) its direction. The arc
/// starts at the angle θ_a = −γ − arcsin(c k/2) (see [`arc_piece`]). The
/// extension reaches the axis at the angle θ_p, a distance e ahead of the
/// meplat: sin θ_p = sin θ_a − e k and cos θ_p = cos θ_a − m k (the
/// parameterisation of [`Circle`] with f = 0). Squaring and adding,
/// k e² + 2σ e − m (2 cos θ_a − k m) = 0 with σ = −sin θ_a > 0, whose
/// positive root, written without cancellation, is
///
/// e = m (2 cos θ_a − k m)/(σ + √(σ² + k m (2 cos θ_a − k m))),
///
/// which tends to the cone's m/tan γ as k → 0. Then L̂ = L + e and the
/// equation is G(k) = (L̂(k)² + ¼) k − h = 0.
///
/// Bracket. G(0) = −h < 0. The largest admissible curvature is that of the
/// tangent ogive, R_tan = c²/(2δ), whose extension has R_T = R exactly
/// (its centre is (L, ½ − R), so L̂² + (½ − R)² = R²), giving
/// G = 1 − h ≥ 0, unless the extension stops being single-valued first:
/// cos θ_p ≥ 0 requires the centre to be on or below the axis, and the
/// circle through both points centred on the axis has
/// x_c = (L² + ¼ − m²)/(2L), R_c = √(x_c² + m²). That limit applies when
/// L² < δ (½ + m), where R_c > R_tan; G may then be negative at it and the
/// headshape is not attainable.
///
/// Uniqueness. That G increases with k over the bracket, so that the root
/// is the only one, is not proved here. It was established numerically:
/// R_T/R, evaluated from the circle's centre in 30-digit arithmetic, was
/// strictly increasing in k across every one of 400 equal steps of the
/// bracket for each of 99 combinations of L (0.2, 0.3, 0.5, 0.7, 1, 1.5,
/// 2, 3, 5, 8 and 12 calibres) and m (0, 0.01, 0.045, 0.1, 0.2, 0.3, 0.4,
/// 0.45 and 0.49 calibres), 39 501 intervals in all, the smallest
/// increase being 3.3e-4. Bisection needs only the sign change, which
/// holds in any case, and returns a root of G whatever its shape; the
/// scan is what says there is no other. The root is found by bisection
/// continued until the interval can no
/// longer be halved in `f64`, so the root of the computed G is located to
/// one unit in the last place; G itself carries a relative rounding error
/// of a few 1e-16.
fn nose_arc_radius(length: f64, meplat: f64, headshape: f64) -> Result<f64, Error> {
    let unattainable = || {
        invalid(
            "headshape parameter",
            headshape,
            "a headshape parameter R_T/R that a circular-arc nose of this length and meplat can have while staying single-valued when extended to a point; lower the headshape, lengthen the nose or narrow the meplat",
        )
    };
    let rise = 0.5 - meplat;
    let chord = hypot(length, rise);
    let tangent_radius = chord * (chord / (2.0 * rise));
    let limit_radius = if length * length >= rise * (0.5 + meplat) {
        tangent_radius
    } else {
        let center = (length * length + 0.25 - meplat * meplat) / (2.0 * length);
        hypot(center, meplat)
    };
    if meplat == 0.0 {
        let radius = (length * length + 0.25) / headshape;
        return if radius >= limit_radius * (1.0 - ROUNDING_SLACK) {
            Ok(radius.max(limit_radius))
        } else {
            Err(unattainable())
        };
    }
    let direction = atan2(rise, length);
    let residual = |k: f64| -> f64 {
        let half = 0.5 * chord * k;
        let beta = atan2(half, sqrt(((1.0 - half) * (1.0 + half)).max(0.0)));
        let theta_a = -direction - beta;
        let sigma = -sin(theta_a);
        let drop = meplat * (2.0 * cos(theta_a) - k * meplat);
        let extension = drop / (sigma + sqrt((sigma * sigma + k * drop).max(0.0)));
        let extended = length + extension;
        (extended * extended + 0.25) * k - headshape
    };
    let mut high = 1.0 / limit_radius;
    if limit_radius <= tangent_radius {
        // The tangent ogive: R_T = R exactly, whatever the rounding of G.
        #[allow(clippy::float_cmp)]
        if headshape == 1.0 {
            return Ok(tangent_radius);
        }
    } else if residual(high) < 0.0 {
        return Err(unattainable());
    }
    let mut low = 0.0;
    loop {
        let middle = 0.5 * (low + high);
        if !(middle > low && middle < high) {
            break;
        }
        if residual(middle) < 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    Ok((1.0 / high).max(limit_radius))
}

#[derive(Debug, Clone, PartialEq)]
struct Region {
    profile: Profile,
    /// kg/m³; 0 for a cavity.
    density: f64,
}

/// A body of revolution made of uniform-density regions: an outer body
/// with inserts of other materials (a lead core in a jacket, a steel
/// penetrator, a polymer tip) and cavities (a hollow point, a hollow base).
///
/// # Nesting rule
///
/// Regions are added in order, and each new region replaces whatever
/// earlier material it occupies. A new region must lie inside the outer
/// profile, and wherever it shares a stretch of the axis with an earlier
/// insert or cavity it must lie wholly inside that one too (its radius not
/// greater, anywhere on the shared stretch): regions may be nested or
/// separate along the axis, but their surfaces may not cross. A region may
/// span several earlier ones along the axis, as a polymer tip does when it
/// fills the nose of the jacket and its stem continues into the front of
/// the core; it is split internally where the earlier regions start and
/// end, and on each stretch it displaces the innermost earlier region
/// there. Surfaces may touch (a tolerance of 1e-12 of the outer profile's
/// largest radius is allowed).
///
/// So add the parts from the outside in: jacket (the outer body), then
/// core, then whatever sits inside the core. An insert may be added inside
/// a cavity (a plug in a hollow base, a tip seated in a hollow point): add
/// the cavity first, then the insert, which displaces nothing there and
/// contributes its whole density.
///
/// # Example
///
/// A jacketed, polymer-tipped boattail bullet, and its spin properties:
///
/// ```
/// use openballistics::estimation::{Body, Curvature, Profile};
/// use openballistics::stability::{SpinProperties, Twist};
/// use openballistics::units::{Density, Length};
///
/// let mm = Length::from_millimeters;
/// let density = Density::from_kilograms_per_cubic_meter;
/// // Outer shape: a secant ogive, a cylinder and a boattail.
/// let jacket = Profile::builder(mm(0.0), mm(0.0))
///     .arc_to(mm(21.0), mm(3.91), mm(110.0), Curvature::Convex)
///     .line_to(mm(29.0), mm(3.91))
///     .line_to(mm(33.5), mm(3.2))
///     .build()?;
/// // Lead core with a flat front face, seated on the base.
/// let core = Profile::builder(mm(6.5), mm(1.0))
///     .arc_to(mm(21.0), mm(3.2), mm(140.0), Curvature::Convex)
///     .line_to(mm(29.0), mm(3.2))
///     .line_to(mm(33.5), mm(2.5))
///     .build()?;
/// // Polymer tip: the first 5 mm of the nose, then a stem that reaches
/// // into the front of the core.
/// let tip_base = jacket.radius_at(mm(5.0)).expect("inside the profile");
/// let tip = Profile::builder(mm(0.0), mm(0.0))
///     .arc_to(mm(5.0), tip_base, mm(110.0), Curvature::Convex)
///     .line_to(mm(5.0), mm(0.6))
///     .line_to(mm(8.0), mm(0.6))
///     .build()?;
/// let body = Body::new(jacket, density(8900.0))?
///     .with_insert(core, density(11_340.0))?
///     .with_insert(tip, density(1100.0))?;
/// let properties = body.mass_properties();
///
/// let spin = SpinProperties::new(
///     properties.mass(),
///     mm(7.82),
///     properties.axial_moment_of_inertia(),
///     properties.transverse_moment_of_inertia(),
///     Twist::right_hand(Length::from_inches(10.0))?,
/// )?;
/// # let _ = spin;
/// # Ok::<(), openballistics::Error>(())
/// ```
#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "BodyData", into = "BodyData")
)]
pub struct Body {
    outer: Region,
    inclusions: Vec<Region>,
    properties: MassProperties,
}

impl Body {
    /// A homogeneous body with the given outer profile and density.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the density is finite
    /// and positive.
    pub fn new(outer: Profile, density: Density) -> Result<Self, Error> {
        let outer = Region {
            profile: outer,
            density: checked_density(density)?,
        };
        let properties = mass_properties_of(&[&outer], QUADRATURE_POINTS, MAX_PANEL)?;
        Ok(Self {
            outer,
            inclusions: Vec::new(),
            properties,
        })
    }

    /// Adds a region of another material, replacing whatever the body has
    /// there: a core inside a jacket, a penetrator, a polymer tip.
    ///
    /// The region must obey the [nesting rule](Body#nesting-rule). In
    /// particular an insert that enters an earlier insert must fit inside
    /// it there: a tip whose stem is wider than the front of the core it
    /// enters is refused, because it is not contained in the core. Model
    /// the recess explicitly in that case (give the core the shape it has
    /// around the stem, or add the recess to the body as a region of its
    /// own before the tip).
    ///
    /// # Errors
    ///
    /// - [`Error::InvalidParameter`] unless the density is finite and
    ///   positive.
    /// - [`Error::RegionNotNested`] if the region breaks the nesting rule.
    pub fn with_insert(self, profile: Profile, density: Density) -> Result<Self, Error> {
        let density = checked_density(density)?;
        self.with_region(profile, density)
    }

    /// Adds a cavity (a region of zero density): a hollow point, a hollow
    /// base, an air space under a tip.
    ///
    /// # Errors
    ///
    /// - [`Error::RegionNotNested`] if the cavity breaks the
    ///   [nesting rule](Body#nesting-rule).
    /// - [`Error::InvalidParameter`] if the cavities leave no material:
    ///   the mass and both moments of inertia must stay above 1e-12 of the
    ///   sum of the magnitudes of the terms that form them.
    pub fn with_cavity(self, profile: Profile) -> Result<Self, Error> {
        self.with_region(profile, 0.0)
    }

    fn with_region(mut self, profile: Profile, density: f64) -> Result<Self, Error> {
        check_nesting(&self.regions(), &profile)?;
        self.inclusions.push(Region { profile, density });
        self.properties = mass_properties_of(&self.regions(), QUADRATURE_POINTS, MAX_PANEL)?;
        Ok(self)
    }

    /// The regions in the order they were added, the outer body first.
    fn regions(&self) -> Vec<&Region> {
        core::iter::once(&self.outer)
            .chain(self.inclusions.iter())
            .collect()
    }

    /// The outer profile.
    #[must_use]
    pub fn outer(&self) -> &Profile {
        &self.outer.profile
    }

    /// The density of the outer body.
    #[must_use]
    pub fn density(&self) -> Density {
        Density::from_kilograms_per_cubic_meter(self.outer.density)
    }

    /// The mass, centre of gravity and moments of inertia of the body.
    ///
    /// The values were computed and checked when the body was built, so
    /// this cannot fail.
    #[must_use]
    pub fn mass_properties(&self) -> MassProperties {
        self.properties
    }
}

fn checked_density(density: Density) -> Result<f64, Error> {
    let value = density.kilograms_per_cubic_meter();
    if value.is_finite() && value > 0.0 {
        Ok(value)
    } else {
        Err(invalid(
            "density",
            value,
            "a finite, positive density (kg/m³); a cavity is added with `with_cavity`",
        ))
    }
}

fn not_nested(reason: &'static str, x: f64) -> Error {
    Error::RegionNotNested {
        reason,
        axial_position_m: x,
    }
}

/// The stretches of the axis into which the earlier regions divide a new
/// profile: its own range cut at every start and end of an earlier region
/// inside it. On each stretch (a, b) every earlier region either covers the
/// whole stretch or none of it.
fn stretches(earlier: &[&Region], profile: &Profile) -> Vec<(f64, f64)> {
    let (start, end) = (profile.start_x, profile.end_x);
    let mut cuts: Vec<f64> = alloc::vec![start, end];
    for region in earlier {
        for x in [region.profile.start_x, region.profile.end_x] {
            if x > start && x < end {
                cuts.push(x);
            }
        }
    }
    intervals(cuts)
}

/// The intervals of positive length between consecutive distinct values.
fn intervals(mut cuts: Vec<f64>) -> Vec<(f64, f64)> {
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    cuts.iter()
        .zip(cuts.iter().skip(1))
        .map(|(&a, &b)| (a, b))
        .collect()
}

/// Whether a region covers the stretch a ≤ x ≤ b.
fn covers(region: &Region, a: f64, b: f64) -> bool {
    region.profile.start_x <= a && b <= region.profile.end_x
}

/// Checks the nesting rule for a new profile against the earlier regions
/// (the outer body first).
///
/// On each stretch the new profile must be covered by the outer body and
/// must not rise above any earlier region covering the stretch by more
/// than the tolerance. The comparison is exact, not sampled: the stretch
/// is cut where either profile changes segment, and on each part
/// g = f_earlier − f_new is a smooth function, whose minimum is at an end
/// or at an interior stationary point; g is evaluated at all of them (see
/// [`stationary_points`]).
fn check_nesting(earlier: &[&Region], profile: &Profile) -> Result<(), Error> {
    let Some(outer) = earlier.first() else {
        return Ok(());
    };
    let tolerance = NESTING_TOLERANCE * outer.profile.max_radius;
    for (a, b) in stretches(earlier, profile) {
        if !covers(outer, a, b) {
            return Err(not_nested(
                "the region extends beyond the ends of the outer profile",
                if a < outer.profile.start_x { a } else { b },
            ));
        }
        for region in earlier.iter().filter(|r| covers(r, a, b)) {
            let mut cuts: Vec<f64> = alloc::vec![a, b];
            for piece in profile.pieces.iter().chain(region.profile.pieces.iter()) {
                for x in [piece.xa, piece.xb] {
                    if x > a && x < b {
                        cuts.push(x);
                    }
                }
            }
            for (p, q) in intervals(cuts) {
                let (Some(inner), Some(outside)) =
                    (profile.piece_over(p, q), region.profile.piece_over(p, q))
                else {
                    return Err(not_nested(
                        "the region's profile could not be compared with an earlier region here",
                        p,
                    ));
                };
                let mut points: Vec<f64> = alloc::vec![p, q];
                points.extend(
                    stationary_points(inner, outside)
                        .into_iter()
                        .flatten()
                        .filter(|&x| x > p && x < q),
                );
                for x in points {
                    if outside.radius_at(x) - inner.radius_at(x) < -tolerance {
                        return Err(not_nested(
                            "the region's radius exceeds that of the outer profile or of an earlier insert or cavity that it enters; a region must lie inside every earlier region wherever they share a stretch of the axis",
                            x,
                        ));
                    }
                }
            }
        }
    }
    Ok(())
}

/// Candidate axial positions of the interior stationary points of the
/// difference of the radii of two pieces, where their slopes are equal.
/// The list may hold points that are not stationary or lie outside the
/// pieces; the caller keeps those in its interval and evaluates the
/// difference there, which is harmless.
///
/// - Line and line: the difference is linear; none.
/// - Arc and line: the arc's slope is df/dx = −s tan θ (from
///   f = y_c + s R cos θ, x = x_c + R sin θ); it equals the line's slope m
///   at θ = atan(−s m), one point.
/// - Arc and arc: with u_i = x − x_ci, the slope of arc i is
///   −s_i u_i/√(R_i² − u_i²). Equating the squares,
///   u_1² (R_2² − u_2²) = u_2² (R_1² − u_1²), that is u_1 R_2 = ± u_2 R_1:
///   two linear equations, x = (x_c1 R_2 ∓ x_c2 R_1)/(R_2 ∓ R_1).
///
/// These positions come from the centres and can be off by the rounding of
/// a centre far away (about ε R). That does not matter: at a stationary
/// point the difference of the radii is flat, so an error δ in its
/// position changes the difference evaluated there only by the order of
/// δ²/R, and the radii themselves are evaluated by [`Piece::radius_at`],
/// not from the centres.
fn stationary_points(first: &Piece, second: &Piece) -> [Option<f64>; 2] {
    let line_slope = |p: &Piece| (p.rb - p.ra) / (p.xb - p.xa);
    let arc_line = |circle: &Circle, slope: f64| {
        let theta = atan(-circle.sign * slope);
        Some(circle.x0 + circle.point(theta - circle.mid).0)
    };
    match (first.curve, second.curve) {
        (Curve::Line, Curve::Line) => [None, None],
        (Curve::Arc { circle, .. }, Curve::Line) => [arc_line(&circle, line_slope(second)), None],
        (Curve::Line, Curve::Arc { circle, .. }) => [arc_line(&circle, line_slope(first)), None],
        (Curve::Arc { circle: c1, .. }, Curve::Arc { circle: c2, .. }) => {
            let (x1, x2) = (c1.center_x(), c2.center_x());
            let solve = |sign: f64| {
                let denominator = c2.radius - sign * c1.radius;
                let x = (x1 * c2.radius - sign * x2 * c1.radius) / denominator;
                x.is_finite().then_some(x)
            };
            [solve(1.0), solve(-1.0)]
        }
    }
}

/// One term of the sum over regions: a piece of a region's profile on one
/// stretch, with the density it adds there (the region's density minus
/// that of the innermost earlier region covering the stretch) and the
/// change it makes to the material indicator (1 where there is material,
/// 0 in a cavity).
struct Term {
    piece: Piece,
    density_increment: f64,
    material_increment: f64,
}

fn terms(regions: &[&Region]) -> Vec<Term> {
    let mut terms = Vec::new();
    for (index, region) in regions.iter().enumerate() {
        let earlier = regions.get(..index).unwrap_or(&[]);
        let material = |density: f64| if density > 0.0 { 1.0 } else { 0.0 };
        for (a, b) in stretches(earlier, &region.profile) {
            // The earlier regions covering a stretch are nested in the
            // order they were added, so the innermost is the last.
            let displaced = earlier
                .iter()
                .rev()
                .find(|r| covers(r, a, b))
                .map_or(0.0, |r| r.density);
            for piece in &region.profile.pieces {
                let (p, q) = (piece.xa.max(a), piece.xb.min(b));
                if q > p {
                    terms.push(Term {
                        piece: piece.clipped(p, q),
                        density_increment: region.density - displaced,
                        material_increment: material(region.density) - material(displaced),
                    });
                }
            }
        }
    }
    terms
}

/// The mass properties of the regions (the outer body first, already
/// checked for nesting), with an n-point rule on panels of at most
/// `max_panel` for the arcs.
///
/// Two passes: the mass and the first moment about the nose of the outer
/// profile give the centre of gravity; the transverse moment is then
/// integrated about the centre of gravity itself.
fn mass_properties_of(
    regions: &[&Region],
    points: usize,
    max_panel: f64,
) -> Result<MassProperties, Error> {
    let rule = gauss_legendre(points);
    let terms = terms(regions);
    let (nose, base) = regions.first().map_or((0.0, 0.0), |outer| {
        (outer.profile.start_x, outer.profile.end_x)
    });

    let (mut mass, mut moment, mut axial, mut volume) = (0.0, 0.0, 0.0, 0.0);
    let (mut mass_scale, mut axial_scale) = (0.0, 0.0);
    for term in &terms {
        let i = term.piece.integrals(nose, &rule, max_panel);
        let rho = term.density_increment;
        mass += rho * PI * i.f2;
        moment += rho * PI * i.xf2;
        axial += rho * FRAC_PI_2 * i.f4;
        volume += term.material_increment * PI * i.f2;
        mass_scale += fabs(rho) * PI * i.f2;
        axial_scale += fabs(rho) * FRAC_PI_2 * i.f4;
    }
    if !(mass.is_finite() && mass > MIN_MATERIAL_FRACTION * mass_scale) {
        return Err(invalid(
            "body mass",
            mass,
            "material left after the cavities are subtracted: a mass (kg) above 1e-12 of the sum of the magnitudes of the terms that form it",
        ));
    }
    if !(axial.is_finite() && axial > MIN_MATERIAL_FRACTION * axial_scale) {
        return Err(invalid(
            "body axial moment of inertia",
            axial,
            "an axial moment of inertia (kg·m²) above 1e-12 of the sum of the magnitudes of the terms that form it: below that it is rounding noise, the material left being too close to the axis next to the regions that cancel",
        ));
    }
    let from_nose = moment / mass;
    let center = nose + from_nose;

    let (mut transverse, mut transverse_scale) = (0.0, 0.0);
    for term in &terms {
        let i = term.piece.integrals(center, &rule, max_panel);
        let rho = term.density_increment;
        transverse += rho * PI * (0.25 * i.f4 + i.x2f2);
        transverse_scale += fabs(rho) * PI * (0.25 * i.f4 + i.x2f2);
    }
    if !(transverse.is_finite() && transverse > MIN_MATERIAL_FRACTION * transverse_scale) {
        return Err(invalid(
            "body transverse moment of inertia",
            transverse,
            "a transverse moment of inertia (kg·m²) above 1e-12 of the sum of the magnitudes of the terms that form it: below that it is rounding noise, the material left being too small next to the regions that cancel",
        ));
    }
    Ok(MassProperties {
        mass: Mass::from_kilograms(mass),
        volume: Volume::from_cubic_meters(volume),
        center_of_gravity: Length::from_meters(center),
        center_of_gravity_from_base: Length::from_meters((base - nose) - from_nose),
        axial_moment_of_inertia: MomentOfInertia::from_kilogram_square_meters(axial),
        transverse_moment_of_inertia: MomentOfInertia::from_kilogram_square_meters(transverse),
    })
}

/// The mass properties of a [`Body`], from [`Body::mass_properties`].
///
/// The moments of inertia are those [`SpinProperties::new`] takes: the
/// axial one about the axis of symmetry and the transverse one about an
/// axis through the centre of gravity perpendicular to it.
///
/// [`SpinProperties::new`]: crate::stability::SpinProperties::new
///
/// With the `serde` feature the values are checked on deserialization:
/// the mass, the volume and both moments of inertia must be finite and
/// positive and the two centre-of-gravity lengths finite, as they are for
/// every value this library computes.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(serde::Serialize, serde::Deserialize),
    serde(try_from = "MassPropertiesData", into = "MassPropertiesData")
)]
pub struct MassProperties {
    mass: Mass,
    volume: Volume,
    center_of_gravity: Length,
    center_of_gravity_from_base: Length,
    axial_moment_of_inertia: MomentOfInertia,
    transverse_moment_of_inertia: MomentOfInertia,
}

/// Serialized form of [`MassProperties`]; validated on deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct MassPropertiesData {
    mass: Mass,
    volume: Volume,
    center_of_gravity: Length,
    center_of_gravity_from_base: Length,
    axial_moment_of_inertia: MomentOfInertia,
    transverse_moment_of_inertia: MomentOfInertia,
}

#[cfg(feature = "serde")]
impl TryFrom<MassPropertiesData> for MassProperties {
    type Error = Error;

    fn try_from(data: MassPropertiesData) -> Result<Self, Error> {
        let positive = |parameter: &'static str, value: f64, expected: &'static str| {
            if value.is_finite() && value > 0.0 {
                Ok(())
            } else {
                Err(invalid(parameter, value, expected))
            }
        };
        let finite = |parameter: &'static str, value: f64, expected: &'static str| {
            if value.is_finite() {
                Ok(())
            } else {
                Err(invalid(parameter, value, expected))
            }
        };
        positive(
            "mass",
            data.mass.kilograms(),
            "a finite, positive mass (kg)",
        )?;
        positive(
            "volume",
            data.volume.cubic_meters(),
            "a finite, positive volume (m³)",
        )?;
        finite(
            "centre of gravity",
            data.center_of_gravity.meters(),
            "a finite axial coordinate (m)",
        )?;
        finite(
            "centre of gravity from base",
            data.center_of_gravity_from_base.meters(),
            "a finite distance (m)",
        )?;
        positive(
            "axial moment of inertia",
            data.axial_moment_of_inertia.kilogram_square_meters(),
            "a finite, positive moment of inertia (kg·m²)",
        )?;
        positive(
            "transverse moment of inertia",
            data.transverse_moment_of_inertia.kilogram_square_meters(),
            "a finite, positive moment of inertia (kg·m²)",
        )?;
        Ok(Self {
            mass: data.mass,
            volume: data.volume,
            center_of_gravity: data.center_of_gravity,
            center_of_gravity_from_base: data.center_of_gravity_from_base,
            axial_moment_of_inertia: data.axial_moment_of_inertia,
            transverse_moment_of_inertia: data.transverse_moment_of_inertia,
        })
    }
}

#[cfg(feature = "serde")]
impl From<MassProperties> for MassPropertiesData {
    fn from(p: MassProperties) -> Self {
        Self {
            mass: p.mass,
            volume: p.volume,
            center_of_gravity: p.center_of_gravity,
            center_of_gravity_from_base: p.center_of_gravity_from_base,
            axial_moment_of_inertia: p.axial_moment_of_inertia,
            transverse_moment_of_inertia: p.transverse_moment_of_inertia,
        }
    }
}

impl MassProperties {
    /// The mass.
    #[must_use]
    pub fn mass(&self) -> Mass {
        self.mass
    }

    /// The volume of material: the outer body less its cavities.
    #[must_use]
    pub fn volume(&self) -> Volume {
        self.volume
    }

    /// The axial coordinate of the centre of gravity, in the coordinate of
    /// the profiles.
    #[must_use]
    pub fn center_of_gravity(&self) -> Length {
        self.center_of_gravity
    }

    /// The distance of the centre of gravity ahead of the base (the end of
    /// the outer profile).
    #[must_use]
    pub fn center_of_gravity_from_base(&self) -> Length {
        self.center_of_gravity_from_base
    }

    /// The moment of inertia about the axis of symmetry, I_x.
    #[must_use]
    pub fn axial_moment_of_inertia(&self) -> MomentOfInertia {
        self.axial_moment_of_inertia
    }

    /// The moment of inertia about an axis through the centre of gravity
    /// perpendicular to the axis of symmetry, I_y.
    #[must_use]
    pub fn transverse_moment_of_inertia(&self) -> MomentOfInertia {
        self.transverse_moment_of_inertia
    }

    /// The properties of the same body with every density multiplied by
    /// one factor so that the mass is `mass`.
    ///
    /// The mass and both moments of inertia scale by the factor; the
    /// volume and the centre of gravity do not change. This is the way to
    /// use a weighed mass. It is exact when the ratios between the
    /// densities of the parts are right (in particular for a homogeneous
    /// body); wrong ratios leave the centre of gravity and the ratios of
    /// the moments to the mass as they were.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidParameter`] unless the mass is finite and
    /// positive.
    pub fn scaled_to_mass(&self, mass: Mass) -> Result<Self, Error> {
        let kilograms = mass.kilograms();
        if !(kilograms.is_finite() && kilograms > 0.0) {
            return Err(invalid("mass", kilograms, "a finite, positive mass (kg)"));
        }
        let factor = mass / self.mass;
        Ok(Self {
            mass,
            axial_moment_of_inertia: self.axial_moment_of_inertia * factor,
            transverse_moment_of_inertia: self.transverse_moment_of_inertia * factor,
            ..*self
        })
    }
}

/// Serialized form of a [`Profile`]; validated on deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct ProfileData {
    start_x: Length,
    start_radius: Length,
    segments: Vec<ProfileSegment>,
}

#[cfg(feature = "serde")]
impl TryFrom<ProfileData> for Profile {
    type Error = Error;
    fn try_from(data: ProfileData) -> Result<Self, Error> {
        Self::from_segments(data.start_x, data.start_radius, data.segments)
    }
}

#[cfg(feature = "serde")]
impl From<Profile> for ProfileData {
    fn from(profile: Profile) -> Self {
        Self {
            start_x: Length::from_meters(profile.start_x),
            start_radius: Length::from_meters(profile.start_radius),
            segments: profile.segments,
        }
    }
}

/// Serialized form of an insert (`density` given) or cavity (`None`).
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct RegionData {
    profile: Profile,
    density: Option<Density>,
}

/// Serialized form of a [`Body`]; validated on deserialization.
#[cfg(feature = "serde")]
#[derive(serde::Serialize, serde::Deserialize)]
struct BodyData {
    outer: Profile,
    density: Density,
    regions: Vec<RegionData>,
}

#[cfg(feature = "serde")]
impl TryFrom<BodyData> for Body {
    type Error = Error;
    fn try_from(data: BodyData) -> Result<Self, Error> {
        let mut body = Self::new(data.outer, data.density)?;
        for region in data.regions {
            body = match region.density {
                Some(density) => body.with_insert(region.profile, density)?,
                None => body.with_cavity(region.profile)?,
            };
        }
        Ok(body)
    }
}

#[cfg(feature = "serde")]
impl From<Body> for BodyData {
    fn from(body: Body) -> Self {
        Self {
            outer: body.outer.profile,
            density: Density::from_kilograms_per_cubic_meter(body.outer.density),
            regions: body
                .inclusions
                .into_iter()
                .map(|region| RegionData {
                    profile: region.profile,
                    density: (region.density > 0.0)
                        .then(|| Density::from_kilograms_per_cubic_meter(region.density)),
                })
                .collect(),
        }
    }
}

#[cfg(test)]
mod tests {
    use alloc::vec;

    use super::*;

    fn rel(a: f64, b: f64) -> f64 {
        ((a - b) / b).abs()
    }

    /// NIST Digital Library of Mathematical Functions, Table 3.5.2: nodes
    /// ±x_k and weights w_k of the 10-point Gauss–Legendre formula.
    #[allow(clippy::excessive_precision)]
    const DLMF_TABLE_3_5_2: [(f64, f64); 5] = [
        (0.148_874_338_981_631_211, 0.295_524_224_714_752_870),
        (0.433_395_394_129_247_191, 0.269_266_719_309_996_355),
        (0.679_409_568_299_024_406, 0.219_086_362_515_982_044),
        (0.865_063_366_688_984_511, 0.149_451_349_150_580_593),
        (0.973_906_528_517_171_720, 0.066_671_344_308_688_138),
    ];

    /// DLMF Table 3.5.3: the 20-point formula (printed to 21 digits, given
    /// here to the 18 an `f64` literal can use).
    #[allow(clippy::excessive_precision)]
    const DLMF_TABLE_3_5_3: [(f64, f64); 10] = [
        (0.076_526_521_133_497_333_8, 0.152_753_387_130_725_850_7),
        (0.227_785_851_141_645_078_1, 0.149_172_986_472_603_746_8),
        (0.373_706_088_715_419_560_7, 0.142_096_109_318_382_051_3),
        (0.510_867_001_950_827_098_0, 0.131_688_638_449_176_626_9),
        (0.636_053_680_726_515_025_5, 0.118_194_531_961_518_417_3),
        (0.746_331_906_460_150_792_6, 0.101_930_119_817_240_435_0),
        (0.839_116_971_822_218_823_4, 0.083_276_741_576_704_748_7),
        (0.912_234_428_251_325_905_9, 0.062_672_048_334_109_063_6),
        (0.963_971_927_277_913_791_3, 0.040_601_429_800_386_941_3),
        (0.993_128_599_185_094_924_8, 0.017_614_007_139_152_118_3),
    ];

    fn check_rule(n: usize, table: &[(f64, f64)]) {
        let rule = gauss_legendre(n);
        assert_eq!(rule.points.len(), n);
        let half = n / 2;
        for (k, &(x, w)) in table.iter().enumerate() {
            let (positive_x, positive_w) = rule.points[half + k];
            let (negative_x, negative_w) = rule.points[half - 1 - k];
            // Two units in the last place of a number below 1.
            assert!((positive_x - x).abs() <= 2.0 * f64::EPSILON, "node {k}");
            assert!((positive_w - w).abs() <= f64::EPSILON, "weight {k}");
            assert_eq!(negative_x, -positive_x);
            assert_eq!(negative_w, positive_w);
        }
        let total: f64 = rule.points.iter().map(|p| p.1).sum();
        assert!((total - 2.0).abs() <= 4.0 * f64::EPSILON);
    }

    #[test]
    fn ten_point_rule_matches_the_dlmf_table() {
        check_rule(10, &DLMF_TABLE_3_5_2);
    }

    #[test]
    fn twenty_point_rule_matches_the_dlmf_table() {
        check_rule(20, &DLMF_TABLE_3_5_3);
    }

    #[test]
    fn odd_rule_has_a_node_at_zero_and_integrates_polynomials() {
        // The 3-point rule is exact to degree 5: ∫ x⁴ dx over [−1, 1] = 2/5.
        let rule = gauss_legendre(3);
        assert_eq!(rule.points.len(), 3);
        assert_eq!(rule.points[1].0, 0.0);
        let integral: f64 = rule.points.iter().map(|&(x, w)| w * x.powi(4)).sum();
        assert!(rel(integral, 0.4) < 4.0 * f64::EPSILON);
    }

    fn line(xa: f64, ra: f64, xb: f64, rb: f64) -> Piece {
        Piece {
            xa,
            ra,
            xb,
            rb,
            curve: Curve::Line,
        }
    }

    #[test]
    fn line_formulas_reduce_to_the_cylinder() {
        // Cylinder of radius r on [a, b] about c: ∫f² = r²h,
        // ∫(x−c)f² = r²[(b−c)² − (a−c)²]/2, ∫f⁴ = r⁴h,
        // ∫(x−c)²f² = r²[(b−c)³ − (a−c)³]/3.
        let (a, b, r, c) = (0.3, 1.7, 0.45, -0.2);
        let rule = gauss_legendre(10);
        let i = line(a, r, b, r).integrals(c, &rule, MAX_PANEL);
        let h = b - a;
        assert!(rel(i.f2, r * r * h) < 1e-15);
        assert!(rel(i.xf2, r * r * ((b - c).powi(2) - (a - c).powi(2)) / 2.0) < 1e-15);
        assert!(rel(i.f4, r.powi(4) * h) < 1e-15);
        assert!(rel(i.x2f2, r * r * ((b - c).powi(3) - (a - c).powi(3)) / 3.0) < 1e-15);
    }

    #[test]
    fn line_formulas_reduce_to_the_cone() {
        // Cone with apex at a, f = r (x − a)/h, about c = a:
        // ∫f² = r²h/3, ∫(x−a)f² = r²h²/4, ∫f⁴ = r⁴h/5, ∫(x−a)²f² = r²h³/5.
        let (a, h, r) = (0.25, 1.9, 0.6);
        let rule = gauss_legendre(10);
        let i = line(a, 0.0, a + h, r).integrals(a, &rule, MAX_PANEL);
        assert!(rel(i.f2, r * r * h / 3.0) < 1e-15);
        assert!(rel(i.xf2, r * r * h * h / 4.0) < 1e-15);
        assert!(rel(i.f4, r.powi(4) * h / 5.0) < 1e-15);
        assert!(rel(i.x2f2, r * r * h.powi(3) / 5.0) < 1e-15);
        // The same cone reversed (apex at the far end), about its base
        // plane c = a: ∫(x−a)f² = r²h²/12, ∫(x−a)²f² = r²h³/30.
        let i = line(a, r, a + h, 0.0).integrals(a, &rule, MAX_PANEL);
        assert!(rel(i.xf2, r * r * h * h / 12.0) < 1e-15);
        assert!(rel(i.x2f2, r * r * h.powi(3) / 30.0) < 1e-15);
    }

    fn meters(value: f64) -> Length {
        Length::from_meters(value)
    }

    fn region(profile: Profile, density: f64) -> Region {
        Region { profile, density }
    }

    /// The bodies with arcs used to check the quadrature.
    fn arc_bodies() -> Vec<Vec<Region>> {
        let ogive = Profile::builder(meters(0.0), meters(0.0))
            .tangent_ogive_to(meters(3.0), meters(0.5))
            .build()
            .unwrap();
        let secant = Profile::builder(meters(0.0), meters(0.0))
            .arc_to(meters(3.0), meters(0.5), meters(18.5), Curvature::Convex)
            .line_to(meters(4.48), meters(0.5))
            .line_to(meters(5.48), meters(0.377))
            .build()
            .unwrap();
        let core = Profile::builder(meters(0.4), meters(0.0))
            .arc_to(meters(3.0), meters(0.44), meters(20.0), Curvature::Convex)
            .line_to(meters(4.48), meters(0.44))
            .line_to(meters(5.3), meters(0.34))
            .build()
            .unwrap();
        let sphere = Profile::builder(meters(0.0), meters(0.0))
            .arc_to(meters(2.0), meters(0.0), meters(1.0), Curvature::Convex)
            .build()
            .unwrap();
        let concave = Profile::builder(meters(0.0), meters(0.2))
            .arc_to(meters(1.5), meters(0.5), meters(2.0), Curvature::Concave)
            .line_to(meters(2.0), meters(0.5))
            .build()
            .unwrap();
        vec![
            vec![region(ogive, 1.0)],
            vec![region(secant.clone(), 1.0)],
            vec![region(secant, 8900.0), region(core, 11_340.0)],
            vec![region(sphere, 1.0)],
            vec![region(concave, 1.0)],
        ]
    }

    #[test]
    fn more_points_and_smaller_panels_change_nothing() {
        // The truncation error of the 10-point rule on π/8 panels is below
        // the rounding error: a 20-point rule, and panels half as wide,
        // agree to a few units in the last place (4e-15 allows 18).
        for body in arc_bodies() {
            let regions: Vec<&Region> = body.iter().collect();
            let base = mass_properties_of(&regions, 10, MAX_PANEL).unwrap();
            for (points, panel) in [
                (20, MAX_PANEL),
                (10, 0.5 * MAX_PANEL),
                (20, 0.25 * MAX_PANEL),
            ] {
                let other = mass_properties_of(&regions, points, panel).unwrap();
                let pairs = [
                    (base.mass.kilograms(), other.mass.kilograms()),
                    (base.volume.cubic_meters(), other.volume.cubic_meters()),
                    (
                        base.center_of_gravity.meters(),
                        other.center_of_gravity.meters(),
                    ),
                    (
                        base.axial_moment_of_inertia.kilogram_square_meters(),
                        other.axial_moment_of_inertia.kilogram_square_meters(),
                    ),
                    (
                        base.transverse_moment_of_inertia.kilogram_square_meters(),
                        other.transverse_moment_of_inertia.kilogram_square_meters(),
                    ),
                ];
                for (a, b) in pairs {
                    assert!(
                        rel(a, b) < 4e-15,
                        "{points} points, panel {panel}: {a} vs {b}"
                    );
                }
            }
        }
    }

    #[test]
    fn frustum_integrals_about_an_arbitrary_point() {
        // From (1, 1) to (4, 3), f = (2x + 1)/3, about c = 2. Exactly:
        // ∫f² dx = [(2x+1)³/54] = (729 − 27)/54 = 13;
        // ∫(x − 2) f² dx = [(x⁴ − 4x³/3 − 7x²/2 − 2x)/9] = 25/2;
        // ∫f⁴ dx = [(2x+1)⁵/810] = (59049 − 243)/810 = 363/5;
        // ∫(x − 2)² f² dx = [(4x⁵/5 − 3x⁴ + x³/3 + 6x² + 4x)/9] = 98/5.
        let piece = Piece {
            xa: 1.0,
            ra: 1.0,
            xb: 4.0,
            rb: 3.0,
            curve: Curve::Line,
        };
        let i = piece.line_integrals(2.0);
        assert!(rel(i.f2, 13.0) < 4e-16);
        assert!(rel(i.xf2, 12.5) < 4e-16);
        assert!(rel(i.f4, 72.6) < 4e-16);
        assert!(rel(i.x2f2, 19.6) < 4e-16);
        // About c = −3 the moments shift by the binomial expansion:
        // ∫(x + 3) f² = 25/2 + 5·13, ∫(x + 3)² f² = 98/5 + 10·(25/2) + 25·13.
        let i = piece.line_integrals(-3.0);
        assert!(rel(i.xf2, 77.5) < 4e-16);
        assert!(rel(i.x2f2, 469.6) < 4e-16);
    }

    #[test]
    fn clipping_a_long_radius_arc_keeps_its_span() {
        // An arc of radius 1e7 through (0, 0.1) and (3, 0.5) subtends
        // 3e-7 rad about a centre 0.13 rad off the perpendicular. Cut in
        // two at x = 1 (as an earlier region's boundary would), the parts'
        // integrals must add up to the whole's to rounding; a parameter
        // found from asin(sin θ₀ + t/R) − θ₀ would be good to 1e-10 only.
        let profile = Profile::builder(meters(0.0), meters(0.1))
            .arc_to(meters(3.0), meters(0.5), meters(1e7), Curvature::Convex)
            .build()
            .unwrap();
        let whole = profile.pieces[0];
        let rule = gauss_legendre(QUADRATURE_POINTS);
        let total = whole.integrals(0.0, &rule, MAX_PANEL);
        let (front, back) = (whole.clipped(0.0, 1.0), whole.clipped(1.0, 3.0));
        let (a, b) = (
            front.integrals(0.0, &rule, MAX_PANEL),
            back.integrals(0.0, &rule, MAX_PANEL),
        );
        assert!(rel(a.f2 + b.f2, total.f2) < 4e-15);
        assert!(rel(a.xf2 + b.xf2, total.xf2) < 4e-15);
        assert!(rel(a.f4 + b.f4, total.f4) < 4e-15);
        assert!(rel(a.x2f2 + b.x2f2, total.x2f2) < 4e-15);
        // The cut is at the chord's own height to within the bulge,
        // c²/(8R) scaled by the position along the chord: the arc is
        // 0.1 + 0.4/3 + 1·2·(1 + (0.4/3)²)^(3/2)/(2R) high at x = 1 (the
        // parabola of curvature 1/R on the chord).
        let slope: f64 = 0.4 / 3.0;
        let bulge = 1.0 * 2.0 * (1.0 + slope * slope).powf(1.5) / 2e7;
        assert!(rel(front.rb - (0.1 + slope), bulge) < 1e-6);
        assert_eq!(front.rb, back.ra);
    }

    #[test]
    fn arc_points_use_the_given_end_points() {
        // The product forms reproduce the arc's far end point from its
        // near one.
        let profile = Profile::builder(meters(0.0), meters(0.0))
            .arc_to(meters(3.0), meters(0.5), meters(18.5), Curvature::Convex)
            .build()
            .unwrap();
        let Curve::Arc { circle, v1, .. } = profile.pieces[0].curve else {
            panic!("expected an arc");
        };
        let (dx, r) = circle.point(v1);
        assert!((dx - 3.0).abs() < 4e-15);
        assert!((r - 0.5).abs() < 4e-15);
        // The centre is at distance R from both ends.
        let xc = circle.center_x();
        let yc = -circle.radius * libm::cos(circle.mid + circle.v0);
        assert!(rel(libm::hypot(xc, yc), 18.5) < 1e-15);
        assert!(rel(libm::hypot(3.0 - xc, 0.5 - yc), 18.5) < 1e-15);
    }
}
