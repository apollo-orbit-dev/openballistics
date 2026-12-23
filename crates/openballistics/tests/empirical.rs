// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

//! Tests of Miller's empirical stability and twist rule against the
//! numbers printed in its sources, and of its algebraic properties.
//!
//! Sources of the expected values:
//!
//! - \[M05\] D. Miller, "A New Rule for Estimating Rifling Twist: An Aid
//!   to Choosing Bullets and Rifles", *Precision Shooting*, March 2005,
//!   pp. 43–48, section III, "Sample Calculations";
//! - \[M09\] D. Miller, "How Good Are Simple Rules For Estimating Rifling
//!   Twist", *Precision Shooting*, June 2009, pp. 48–52, Table I (inputs,
//!   p. 49) and Table II (estimated twists, column "Tv Miller", p. 50);
//! - \[CM2\] M. W. Courtney and D. G. Miller, "A Stability Formula for
//!   Plastic-Tipped Bullets, Part 2: Experimental Testing",
//!   arXiv:1410.5737, Tables 1 and 2 (p. 4) and the bullet lengths on p. 2.
//!
//! Every other expected value is a closed form evaluated in the test
//! itself. No expected value is an output of the library.

// `approx_constant`: 3.14 here is the printed length, in calibres, of the
// shortest bullet of [M09] Table I, not an approximation of π.
#![allow(
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::approx_constant
)]

use core::f64::consts::PI;

use openballistics::Error;
use openballistics::empirical::MillerStability;
use openballistics::stability::Twist;
use openballistics::units::{Density, Length, Mass, Velocity};
use rand_chacha::ChaCha20Rng;
use rand_chacha::rand_core::{Rng, SeedableRng};

/// The reference air density of the rule, lb/ft³ (\[M05\], section IV).
const REFERENCE_DENSITY_LB_PER_FT3: f64 = 0.075_126;

fn inches(value: f64) -> Length {
    Length::from_inches(value)
}

/// A rule for a mass (grains), a diameter (in), a length (in) and a
/// right-hand twist (in per turn).
fn rule(mass: f64, diameter: f64, length: f64, twist: f64) -> MillerStability {
    MillerStability::new(
        Mass::from_grains(mass),
        inches(diameter),
        inches(length),
        Twist::right_hand(inches(twist)).unwrap(),
    )
    .unwrap()
}

fn at(rule: MillerStability, feet_per_second: f64) -> MillerStability {
    rule.with_muzzle_velocity(Velocity::from_feet_per_second(feet_per_second))
        .unwrap()
}

fn stability(rule: &MillerStability) -> f64 {
    rule.stability_factor().unwrap().value()
}

/// The estimated twist for a stability factor, inches per turn.
fn twist_inches(rule: &MillerStability, stability_factor: f64) -> f64 {
    rule.twist_for(stability_factor)
        .unwrap()
        .twist()
        .length()
        .inches()
}

fn assert_close(actual: f64, expected: f64, tolerance: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{what}: {actual} differs from {expected} by more than {tolerance}"
    );
}

fn assert_relative(actual: f64, expected: f64, tolerance: f64, what: &str) {
    assert!(
        ((actual - expected) / expected).abs() <= tolerance,
        "{what}: {actual} differs from {expected} by more than {tolerance} relative"
    );
}

// ---------------------------------------------------------------------
// [M05], section III: the worked examples.
// ---------------------------------------------------------------------

/// \[M05\] Case 1: m = 168 gr, d = 0.308 in, l = 3.98 calibres, s = 1.80
/// at 2800 ft/s. Printed: t² = 1429.8, t = 37.813 calibres per turn,
/// T = 11.65 in.
#[test]
fn miller_2005_case_1() {
    let d = 0.308;
    let rule = rule(168.0, d, 3.98 * d, 12.0);
    let twist = twist_inches(&rule, 1.80);
    let calibers = twist / d;
    // t² is printed to one decimal: half a unit of it.
    assert_close(calibers * calibers, 1429.8, 0.05, "t squared");
    // The article takes the root of the rounded 1429.8, so its t carries
    // that rounding (0.05/(2 · 37.8) = 0.0007) besides its own (0.0005).
    assert_close(calibers, 37.813, 0.0012, "t");
    // Printed to two decimals.
    assert_close(twist, 11.65, 0.005, "T");
}

/// \[M05\] Case 2: m = 1037 gr, d = 0.7874 in, l = 5.0 calibres,
/// s = 2.59. Printed: t² = 189.27, t = 13.76 calibres per turn.
#[test]
fn miller_2005_case_2() {
    let d = 0.7874;
    let rule = rule(1037.0, d, 5.0 * d, 11.0);
    let calibers = twist_inches(&rule, 2.59) / d;
    // Both are printed to two decimals: half a unit of the last one.
    assert_close(calibers * calibers, 189.27, 0.005, "t squared");
    assert_close(calibers, 13.76, 0.005, "t");
}

/// \[M05\] section III.B: a 70 gr, 0.243 in bullet 0.83 in long
/// (l = 3.4156 calibres), at 2800 and 3350 ft/s, in 12, 13 and 14 in
/// twists, at 59 °F and at −10 °F.
#[test]
fn miller_2005_cold_weather_chain() {
    let bullet = |twist: f64| rule(70.0, 0.243, 0.83, twist);

    // "Safe" twist for s = 2 at 2800 ft/s: printed t = 41.13 calibres and
    // T = 41.13 × 0.243 = 9.994 in. The printed t is rounded to 0.01
    // calibre, which is 0.005 × 0.243 = 0.0012 in on T, besides the
    // rounding of T itself (0.0005 in).
    let safe = twist_inches(&bullet(14.0), 2.0);
    assert_close(safe / 0.243, 41.13, 0.005, "t at 2800 ft/s");
    assert_close(safe, 9.994, 0.0017, "T at 2800 ft/s");

    // The velocity correction at 3350 ft/s: printed f_v = 1.0616, four
    // decimals. It multiplies s at a fixed twist.
    let fast = at(bullet(14.0), 3350.0);
    assert_close(
        stability(&fast) / stability(&bullet(14.0)),
        1.0616,
        0.000_05,
        "f_v at 3350 ft/s",
    );
    // Twist for s = 2 at 3350 ft/s: printed 10.30 in, two decimals.
    assert_close(twist_inches(&fast, 2.0), 10.30, 0.005, "T at 3350 ft/s");

    // The stability factors. The article obtains each from the one before
    // by its eq (D), rounding at every step, starting from the rounded
    // twist 10.30 in (exactly 10.297, 0.03 % on the twist and 0.06 % on
    // s) and the rounded squares of the twist ratios (four digits). The
    // printed values are therefore good to about 1.3e-3; 2e-3 is allowed.
    let chained = 2e-3;
    assert_close(stability(&fast), 1.083, chained, "s, 14 in, 59 °F");

    // −10 °F at standard pressure: the article's air correction is
    // f_TP = (460 − 10)/519, printed 0.8671; the air is denser by its
    // inverse.
    let f_tp: f64 = (460.0 - 10.0) / 519.0;
    assert_close(f_tp, 0.8671, 0.000_05, "f_TP as printed");
    let cold_air = Density::from_pounds_per_cubic_foot(REFERENCE_DENSITY_LB_PER_FT3 / f_tp);
    let cold = |twist: f64| {
        at(bullet(twist), 3350.0)
            .with_air_density(cold_air)
            .unwrap()
    };
    assert_close(stability(&cold(14.0)), 0.939, chained, "s, 14 in, −10 °F");
    assert_close(stability(&cold(13.0)), 1.089, chained, "s, 13 in, −10 °F");
    assert_close(stability(&cold(12.0)), 1.278, chained, "s, 12 in, −10 °F");
    assert_close(
        stability(&at(bullet(12.0), 3350.0)),
        1.473,
        chained,
        "s, 12 in, 59 °F",
    );
    assert_close(
        stability(&at(bullet(13.0), 3350.0)),
        1.256,
        chained,
        "s, 13 in, 59 °F",
    );
}

// ---------------------------------------------------------------------
// [M09], Tables I and II.
// ---------------------------------------------------------------------

/// Six of the 40 cases of \[M09\]: the inputs of Table I (m gr, d in,
/// l calibres, measured s, v ft/s) and the twist the author computed from
/// them with his eqs (1) and (2), Table II, column "Tv Miller" (in). They
/// span the smallest and largest diameters, the shortest and longest
/// bullets and the lowest and highest velocities of the table.
///
/// The twists are printed to two decimals, so a computed twist must be
/// within 0.005 in of the printed one.
#[test]
fn miller_2009_table_ii_twists() {
    // (cartridge, m, d, l, s exp, v exp, Tv Miller)
    let rows = [
        ("Powerlokt (.17 cal)", 26.2, 0.172, 3.14, 4.00, 2800.0, 5.79),
        ("4.32 mm Ball", 27.5, 0.172, 3.89, 1.48, 3696.0, 7.53),
        ("Federal 68 gr", 68.0, 0.224, 4.17, 1.73, 1120.0, 7.11),
        (".50 M33 Ball", 648.5, 0.510, 4.46, 1.81, 2913.0, 15.14),
        ("BRL-1", 66.0, 0.224, 5.48, 1.52, 3136.0, 5.96),
        ("ANSR-5", 1037.0, 0.787, 5.00, 2.67, 2868.0, 10.71),
    ];
    for (name, m, d, l, s, v, printed) in rows {
        let rule = at(rule(m, d, l * d, 10.0), v);
        assert_close(twist_inches(&rule, s), printed, 0.005, name);
    }
}

// ---------------------------------------------------------------------
// The constant.
// ---------------------------------------------------------------------

/// \[M05\] eqs (1) to (5): the rule is s = 8π A²/(ρ t² d⁵ C_Mα B) with
/// A²/B = m d²/(4.83 (1 + l²)) and C_Mα = 0.57 l, at the air density
/// 0.075126 lb/ft³ = 0.304330 gr/in³. That expression, evaluated here
/// from those printed numbers, must agree with the rule. The article
/// rounds 8π/(0.304330 × 4.83 × 0.57) = 29.997 to 30.0, a difference of
/// 0.011 %; 0.02 % is allowed.
#[test]
fn constant_follows_from_its_derivation() {
    // Grains per pound (7000) and cubic inches per cubic foot (1728) are
    // exact.
    let density: f64 = REFERENCE_DENSITY_LB_PER_FT3 * 7000.0 / 1728.0;
    assert_close(density, 0.304_330, 5e-7, "gr/in³ as printed");
    let constant = 8.0 * PI / (density * 4.83 * 0.57);
    assert_relative(constant, 30.0, 2e-4, "the constant");

    let (m, d, l, twist): (f64, f64, f64, f64) = (168.0, 0.308, 3.98, 12.0);
    let t = twist / d;
    let derived = 8.0 * PI * m / (density * t * t * d.powi(3) * 0.57 * l * 4.83 * (1.0 + l * l));
    assert_relative(
        stability(&rule(m, d, l * d, twist)),
        derived,
        2e-4,
        "s from the derivation",
    );
}

// ---------------------------------------------------------------------
// The form for plastic-tipped bullets.
// ---------------------------------------------------------------------

/// A metal length equal to the total length is the original rule, to the
/// last bit.
#[test]
fn metal_length_equal_to_length_is_the_original_rule() {
    let original = at(rule(53.0, 0.224, 0.829, 12.0), 3000.0);
    let tipped = original.with_metal_length(inches(0.829)).unwrap();
    assert_eq!(stability(&tipped), stability(&original));
    assert_eq!(twist_inches(&tipped, 1.5), twist_inches(&original, 1.5));
    assert!(tipped.stability_factor().unwrap().plastic_tip_form());
    assert!(!original.stability_factor().unwrap().plastic_tip_form());
}

/// Only the factor (1 + l²) changes: the two forms are in the ratio
/// (1 + l²)/(1 + l_m²), whatever the velocity and the air.
///
/// The bullets are those of \[CM2\], p. 2: 53 gr with L = 0.829 in and
/// L_m = 0.688 in; 40 gr with L = 0.783 in and L_m = 0.674 in. Their
/// diameter is not printed in the paper; 0.224 in is taken, the bullet
/// diameter of the cartridge it names. The paper's Tables 1 and 2 print
/// both forms for each test velocity at an atmosphere it does not state,
/// which the ratio does not depend on. Each printed value is rounded to
/// three decimals, so the ratio of two of them is good to
/// 0.0005/0.7 + 0.0005/0.9 = 1.3e-3 relative; 2e-3 is allowed.
#[test]
fn plastic_tip_form_changes_only_the_inertia_term() {
    let d: f64 = 0.224;
    // (mass, L, L_m, velocity, printed Eqn 1, printed Eqn 2)
    let rows: [(f64, f64, f64, f64, f64, f64); 4] = [
        (53.0, 0.829, 0.688, 1303.0, 0.734, 1.034),
        (53.0, 0.829, 0.688, 2831.0, 0.95, 1.339),
        (40.0, 0.783, 0.674, 1717.0, 0.714, 0.939),
        (40.0, 0.783, 0.674, 3157.0, 0.875, 1.15),
    ];
    for (m, total, metal, v, printed_original, printed_tipped) in rows {
        let original = at(rule(m, d, total, 12.0), v);
        let tipped = original.with_metal_length(inches(metal)).unwrap();
        let ratio = stability(&tipped) / stability(&original);
        let (l, l_m) = (total / d, metal / d);
        // The closed form, to the rounding of f64.
        assert_relative(
            ratio,
            (1.0 + l * l) / (1.0 + l_m * l_m),
            1e-13,
            "ratio of the forms",
        );
        // The paper's own numbers.
        assert_relative(
            ratio,
            printed_tipped / printed_original,
            2e-3,
            "printed ratio",
        );
    }
}

/// The stability factor varies as the cube root of the velocity
/// (\[M05\] eq (E)). The closed form holds to the rounding of f64; the
/// first and last rows of \[CM2\] Table 1 (1303 and 2831 ft/s, Eqn 2:
/// 1.034 and 1.339, three decimals, so their ratio is good to 1e-3
/// relative) show the same scaling in print.
#[test]
fn stability_scales_as_the_cube_root_of_velocity() {
    let bullet = rule(53.0, 0.224, 0.829, 12.0)
        .with_metal_length(inches(0.688))
        .unwrap();
    let ratio = stability(&at(bullet, 2831.0)) / stability(&at(bullet, 1303.0));
    assert_relative(
        ratio,
        (2831.0_f64 / 1303.0).cbrt(),
        1e-13,
        "cube-root scaling",
    );
    assert_relative(ratio, 1.339 / 1.034, 1e-3, "printed scaling");
    // At the reference velocity the correction is 1.
    assert_relative(
        stability(&at(bullet, 2800.0)),
        stability(&bullet),
        1e-14,
        "reference velocity",
    );
}

// ---------------------------------------------------------------------
// The corrections.
// ---------------------------------------------------------------------

/// Below 1120 ft/s the value for 1120 ft/s is used (\[M05\] eqs (F),
/// (G)): exactly the same result, and (1120/2800)^(1/3) of the one at the
/// reference velocity.
#[test]
fn velocity_correction_is_held_below_1120_feet_per_second() {
    let bullet = rule(168.0, 0.308, 1.226, 12.0);
    let at_floor = at(bullet, 1120.0);
    for v in [1119.0, 900.0, 300.0, 1.0] {
        assert_eq!(stability(&at(bullet, v)), stability(&at_floor), "{v}");
        assert_eq!(
            twist_inches(&at(bullet, v), 1.5),
            twist_inches(&at_floor, 1.5),
            "{v}"
        );
    }
    assert_relative(
        stability(&at_floor) / stability(&bullet),
        (1120.0_f64 / 2800.0).cbrt(),
        1e-13,
        "correction at the floor",
    );
    // Just above the floor the correction moves again.
    assert!(stability(&at(bullet, 1121.0)) > stability(&at_floor));
}

/// The air correction is ρ_std/ρ on the stability factor and its square
/// root on the twist (\[M05\] eq (H)), with ρ_std = 0.075126 lb/ft³.
#[test]
fn stability_is_inversely_proportional_to_air_density() {
    let bullet = at(rule(168.0, 0.308, 1.226, 12.0), 2600.0);
    let reference = Density::from_pounds_per_cubic_foot(REFERENCE_DENSITY_LB_PER_FT3);
    assert_eq!(MillerStability::reference_air_density(), reference);
    assert_eq!(bullet.air_density(), reference);
    // At the reference density the correction is exactly 1.
    let standard = bullet.with_air_density(reference).unwrap();
    assert_eq!(stability(&standard), stability(&bullet));
    for factor in [0.5, 0.8, 1.25, 2.0] {
        let air = Density::from_pounds_per_cubic_foot(REFERENCE_DENSITY_LB_PER_FT3 * factor);
        let other = bullet.with_air_density(air).unwrap();
        assert_relative(
            stability(&other) / stability(&bullet),
            1.0 / factor,
            1e-14,
            "stability factor",
        );
        assert_relative(
            twist_inches(&other, 1.5) / twist_inches(&bullet, 1.5),
            (1.0 / factor).sqrt(),
            1e-14,
            "twist",
        );
    }
}

/// \[M09\], p. 49: with the altitude correction exp(3.158e-5 h), h in
/// feet, a twist chosen for a stability factor at 7000 ft gives about
/// 20 % less at sea level, and for the same stability factor the twist
/// at sea level must be about 10 % smaller. The percentages are printed
/// as whole numbers, so half a percentage point is allowed.
#[test]
fn altitude_statement_of_miller_2009() {
    let density_ratio = (-3.158e-5_f64 * 7000.0).exp();
    let high = Density::from_pounds_per_cubic_foot(REFERENCE_DENSITY_LB_PER_FT3 * density_ratio);
    let sea_level = rule(168.0, 0.308, 1.226, 12.0);
    let at_altitude = sea_level.with_air_density(high).unwrap();
    assert_close(
        stability(&sea_level) / stability(&at_altitude),
        1.0 - 0.20,
        0.005,
        "stability factor at sea level",
    );
    assert_close(
        twist_inches(&sea_level, 1.5) / twist_inches(&at_altitude, 1.5),
        1.0 - 0.10,
        0.005,
        "twist at sea level",
    );
}

// ---------------------------------------------------------------------
// Input checks and flags.
// ---------------------------------------------------------------------

fn is_invalid(result: Result<impl core::fmt::Debug, Error>, parameter: &str) {
    match result {
        Err(Error::InvalidParameter { parameter: p, .. }) => assert_eq!(p, parameter),
        other => panic!("expected an invalid {parameter}, got {other:?}"),
    }
}

#[test]
fn invalid_inputs_are_refused() {
    let twist = Twist::right_hand(inches(12.0)).unwrap();
    let (mass, diameter, length) = (Mass::from_grains(168.0), inches(0.308), inches(1.226));
    for bad in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        is_invalid(
            MillerStability::new(Mass::from_grains(bad), diameter, length, twist),
            "mass",
        );
        is_invalid(
            MillerStability::new(mass, inches(bad), length, twist),
            "diameter",
        );
        is_invalid(
            MillerStability::new(mass, diameter, inches(bad), twist),
            "length",
        );
        let rule = MillerStability::new(mass, diameter, length, twist).unwrap();
        is_invalid(rule.with_metal_length(inches(bad)), "metal length");
        is_invalid(
            rule.with_muzzle_velocity(Velocity::from_feet_per_second(bad)),
            "muzzle velocity",
        );
        is_invalid(
            rule.with_air_density(Density::from_kilograms_per_cubic_meter(bad)),
            "air density",
        );
        is_invalid(rule.twist_for(bad), "stability factor");
    }
    // The metal part cannot be longer than the bullet.
    let rule = MillerStability::new(mass, diameter, length, twist).unwrap();
    is_invalid(rule.with_metal_length(inches(1.227)), "metal length");
    assert!(rule.with_metal_length(inches(1.226)).is_ok());
    // Inputs so extreme that the result overflows give an error, not an
    // infinite or undefined number.
    let extreme = MillerStability::new(
        Mass::from_kilograms(1e300),
        inches(1e-150),
        inches(1e-150),
        twist,
    )
    .unwrap();
    is_invalid(extreme.stability_factor(), "stability factor");
    // For the twist the error names the estimate, not the twist given,
    // which is valid.
    is_invalid(extreme.twist_for(1.5), "estimated twist");
    // An estimated twist that underflows to zero.
    let tiny = MillerStability::new(
        Mass::from_kilograms(1e-300),
        inches(1e-10),
        inches(1e10),
        twist,
    )
    .unwrap();
    is_invalid(tiny.twist_for(1e300), "estimated twist");
}

/// The flags follow the cases of \[M09\], Table I: lengths of 3.14 to
/// 5.48 calibres and velocities of 1120 to 3696 ft/s, ends included.
///
/// The ends of the length range are the table's own bullets: 3.14
/// calibres of 0.172 in (Powerlokt) and 5.48 calibres of 0.224 in
/// (BRL-1). Entered as the product of the two printed numbers, or as
/// that product written out (0.54008 in and 1.22752 in), they must not
/// be flagged, although the quotient of the converted lengths can round
/// to either side of the end. A length one part in 10⁹ beyond an end is
/// outside, and must be flagged.
#[test]
fn flags_mark_estimates_outside_the_tested_cases() {
    let length_flag = |length: f64, d: f64| {
        let rule = rule(66.0, d, length, 6.0);
        let estimate = rule.stability_factor().unwrap();
        let twist = rule.twist_for(1.5).unwrap();
        assert_eq!(
            estimate.length_outside_tested_range(),
            twist.length_outside_tested_range()
        );
        assert!(!estimate.velocity_outside_tested_range());
        assert!(!twist.velocity_outside_tested_range());
        estimate.length_outside_tested_range()
    };
    // The ends, as products and as literals.
    assert!(!length_flag(3.14 * 0.172, 0.172));
    assert!(!length_flag(0.540_08, 0.172));
    assert!(!length_flag(5.48 * 0.224, 0.224));
    assert!(!length_flag(1.227_52, 0.224));
    // The ends at every diameter of [M09] Table I.
    for d in [0.172, 0.224, 0.308, 0.510, 0.787] {
        assert!(!length_flag(3.14 * d, d), "{d}");
        assert!(!length_flag(5.48 * d, d), "{d}");
        // Clearly outside, and inside.
        let nudge = 1e-9;
        assert!(length_flag(3.14 * d * (1.0 - nudge), d), "{d}");
        assert!(length_flag(5.48 * d * (1.0 + nudge), d), "{d}");
        assert!(!length_flag(4.0 * d, d), "{d}");
        assert!(length_flag(3.0 * d, d), "{d}");
        assert!(length_flag(6.0 * d, d), "{d}");
    }

    // It is the total length that is compared with the tested lengths,
    // not the metal length: a bullet of 3.5 calibres whose metal part is
    // 3.0 calibres long is inside.
    let d = 0.224;
    let tipped_inside = rule(53.0, d, 3.5 * d, 12.0)
        .with_metal_length(inches(3.0 * d))
        .unwrap();
    assert!(
        !tipped_inside
            .stability_factor()
            .unwrap()
            .length_outside_tested_range()
    );
    assert!(
        !tipped_inside
            .twist_for(1.5)
            .unwrap()
            .length_outside_tested_range()
    );
    // And a bullet of 5.6 calibres is outside whatever its metal length.
    let tipped_outside = rule(53.0, d, 5.6 * d, 12.0)
        .with_metal_length(inches(5.0 * d))
        .unwrap();
    assert!(
        tipped_outside
            .stability_factor()
            .unwrap()
            .length_outside_tested_range()
    );

    let d = 0.308;
    let velocity_flag = |feet_per_second: f64| {
        let rule = at(rule(168.0, d, 3.98 * d, 12.0), feet_per_second);
        let estimate = rule.stability_factor().unwrap();
        let twist = rule.twist_for(1.5).unwrap();
        assert_eq!(
            estimate.velocity_outside_tested_range(),
            twist.velocity_outside_tested_range()
        );
        assert!(!estimate.length_outside_tested_range());
        estimate.velocity_outside_tested_range()
    };
    assert!(velocity_flag(1119.999));
    assert!(velocity_flag(1120.0 * (1.0 - 1e-9)));
    assert!(!velocity_flag(1120.0));
    assert!(!velocity_flag(2800.0));
    assert!(!velocity_flag(3696.0));
    assert!(velocity_flag(3696.0 * (1.0 + 1e-9)));
    assert!(velocity_flag(3696.001));
    // The ends given in metres per second (1120 and 3696 ft/s are
    // exactly 341.376 and 1126.5408 m/s) are inside too.
    for meters_per_second in [341.376, 1126.5408] {
        let rule = rule(168.0, d, 3.98 * d, 12.0)
            .with_muzzle_velocity(Velocity::from_meters_per_second(meters_per_second))
            .unwrap();
        assert!(
            !rule
                .stability_factor()
                .unwrap()
                .velocity_outside_tested_range()
        );
        assert!(!rule.twist_for(1.5).unwrap().velocity_outside_tested_range());
    }

    // The form used is reported on both results.
    let tipped = rule(53.0, 0.224, 0.829, 12.0)
        .with_metal_length(inches(0.688))
        .unwrap();
    assert!(tipped.stability_factor().unwrap().plastic_tip_form());
    assert!(tipped.twist_for(1.5).unwrap().plastic_tip_form());
    assert!(
        !rule(53.0, 0.224, 0.829, 12.0)
            .twist_for(1.5)
            .unwrap()
            .plastic_tip_form()
    );
}

#[test]
fn accessors_return_the_inputs_and_the_reference_conditions() {
    let twist = Twist::left_hand(inches(9.0)).unwrap();
    let rule =
        MillerStability::new(Mass::from_grains(77.0), inches(0.224), inches(0.995), twist).unwrap();
    assert_eq!(rule.mass(), Mass::from_grains(77.0));
    assert_eq!(rule.diameter(), inches(0.224));
    assert_eq!(rule.length(), inches(0.995));
    assert_eq!(rule.twist(), twist);
    assert_eq!(rule.metal_length(), None);
    // The reference conditions of [M05]: 2800 ft/s and 0.075126 lb/ft³.
    assert_eq!(
        rule.muzzle_velocity(),
        Velocity::from_feet_per_second(2800.0)
    );
    assert_eq!(
        rule.air_density(),
        Density::from_pounds_per_cubic_foot(REFERENCE_DENSITY_LB_PER_FT3)
    );
    assert_eq!(
        MillerStability::reference_muzzle_velocity(),
        Velocity::from_feet_per_second(2800.0)
    );
    let set = rule
        .with_metal_length(inches(0.9))
        .unwrap()
        .with_muzzle_velocity(Velocity::from_meters_per_second(820.0))
        .unwrap()
        .with_air_density(Density::from_kilograms_per_cubic_meter(1.1))
        .unwrap();
    assert_eq!(set.metal_length(), Some(inches(0.9)));
    assert_eq!(
        set.muzzle_velocity(),
        Velocity::from_meters_per_second(820.0)
    );
    assert_eq!(
        set.air_density(),
        Density::from_kilograms_per_cubic_meter(1.1)
    );
}

// ---------------------------------------------------------------------
// The two directions of the rule are inverses.
// ---------------------------------------------------------------------

/// A uniform deviate in [0, 1).
fn unit(rng: &mut ChaCha20Rng) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let value = (rng.next_u64() >> 11) as f64 / (1u64 << 53) as f64;
    value
}

fn between(rng: &mut ChaCha20Rng, low: f64, high: f64) -> f64 {
    low + (high - low) * unit(rng)
}

/// \[M05\] eqs (B) and (C) are one relation solved two ways: the twist
/// estimated for a stability factor, put back in the rule, returns that
/// stability factor, and the twist estimated for the stability factor of
/// a twist is that twist, with its direction. Checked on 2000 random
/// bullets, twists, velocities, air densities and metal lengths, to
/// 1e-13 relative (a square root and a few products of f64).
#[test]
fn twist_and_stability_factor_are_inverse() {
    let mut rng = ChaCha20Rng::seed_from_u64(2005);
    for _ in 0..2000 {
        let diameter = between(&mut rng, 0.17, 0.8);
        let length = diameter * between(&mut rng, 2.0, 7.0);
        let mass = Mass::from_grains(between(&mut rng, 20.0, 1100.0));
        let twist_length = inches(between(&mut rng, 5.0, 20.0));
        let right_hand = unit(&mut rng) < 0.5;
        let twist = if right_hand {
            Twist::right_hand(twist_length).unwrap()
        } else {
            Twist::left_hand(twist_length).unwrap()
        };
        let mut rule = MillerStability::new(mass, inches(diameter), inches(length), twist).unwrap();
        if unit(&mut rng) < 0.5 {
            rule = rule
                .with_metal_length(inches(length * between(&mut rng, 0.7, 1.0)))
                .unwrap();
        }
        if unit(&mut rng) < 0.7 {
            rule = rule
                .with_muzzle_velocity(Velocity::from_feet_per_second(between(
                    &mut rng, 600.0, 4200.0,
                )))
                .unwrap();
        }
        if unit(&mut rng) < 0.7 {
            rule = rule
                .with_air_density(Density::from_kilograms_per_cubic_meter(between(
                    &mut rng, 0.7, 1.5,
                )))
                .unwrap();
        }

        // Stability factor of the twist, then the twist for it.
        let own = stability(&rule);
        let back = rule.twist_for(own).unwrap().twist();
        assert_eq!(back.is_right_hand(), right_hand);
        assert_relative(
            back.length().inches(),
            twist_length.inches(),
            1e-13,
            "twist",
        );

        // Twist for a stability factor, then its stability factor.
        let wanted = between(&mut rng, 0.8, 4.0);
        let estimated = rule.twist_for(wanted).unwrap().twist();
        let mut with_estimated =
            MillerStability::new(mass, inches(diameter), inches(length), estimated).unwrap();
        if let Some(metal) = rule.metal_length() {
            with_estimated = with_estimated.with_metal_length(metal).unwrap();
        }
        let with_estimated = with_estimated
            .with_muzzle_velocity(rule.muzzle_velocity())
            .unwrap()
            .with_air_density(rule.air_density())
            .unwrap();
        assert_relative(stability(&with_estimated), wanted, 1e-13, "stability");
    }
}

/// The direction of the twist does not enter the stability factor.
#[test]
fn stability_factor_does_not_depend_on_the_direction_of_twist() {
    let right = rule(168.0, 0.308, 1.226, 12.0);
    let left = MillerStability::new(
        right.mass(),
        right.diameter(),
        right.length(),
        Twist::left_hand(inches(12.0)).unwrap(),
    )
    .unwrap();
    assert_eq!(stability(&left), stability(&right));
    assert!(!left.twist_for(2.0).unwrap().twist().is_right_hand());
    assert!(right.twist_for(2.0).unwrap().twist().is_right_hand());
}
