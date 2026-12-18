//! Luminosity, magnitude, and distance calculations.
//!
//! All functions use the IAU 2015 / CODATA constants from [`crate::constants`].

use crate::constants;

/// Compute luminosity (W) from radius (m) and effective temperature (K).
///
/// Stefan-Boltzmann law: L = 4π R² σ T⁴.
#[must_use]
#[inline]
pub fn luminosity_from_radius_temp(radius_m: f64, temperature_k: f64) -> f64 {
    4.0 * std::f64::consts::PI * radius_m * radius_m * constants::SIGMA_SB * temperature_k.powi(4)
}

/// Compute luminosity in solar units from radius (solar radii) and temperature (K).
///
/// Returns L / L_sun.
#[must_use]
#[inline]
pub fn luminosity_solar(radius_solar: f64, temperature_k: f64) -> f64 {
    let r_m = radius_solar * constants::R_SUN;
    luminosity_from_radius_temp(r_m, temperature_k) / constants::L_SUN
}

/// Compute absolute bolometric magnitude from luminosity (solar luminosities).
///
/// M_bol = M_bol,sun − 2.5 log₁₀(L / L_sun).
#[must_use]
#[inline]
pub fn absolute_bolometric_magnitude(luminosity_solar: f64) -> f64 {
    if luminosity_solar <= 0.0 {
        return f64::INFINITY;
    }
    constants::M_BOL_SUN - 2.5 * luminosity_solar.log10()
}

/// Compute luminosity (solar luminosities) from absolute bolometric magnitude.
///
/// L / L_sun = 10^((M_bol,sun − M_bol) / 2.5).
#[must_use]
#[inline]
pub fn luminosity_from_abs_bol_mag(absolute_bol_mag: f64) -> f64 {
    10.0_f64.powf((constants::M_BOL_SUN - absolute_bol_mag) / 2.5)
}

/// Compute distance modulus: m − M = 5 log₁₀(d / 10 pc).
///
/// `distance_pc` is distance in parsecs.
#[must_use]
#[inline]
pub fn distance_modulus(distance_pc: f64) -> f64 {
    if distance_pc <= 0.0 {
        return f64::NEG_INFINITY;
    }
    5.0 * (distance_pc / 10.0).log10()
}

/// Compute distance (parsecs) from distance modulus.
///
/// d = 10^((μ + 5) / 5) = 10 × 10^(μ/5).
#[must_use]
#[inline]
pub fn distance_from_modulus(modulus: f64) -> f64 {
    10.0 * 10.0_f64.powf(modulus / 5.0)
}

/// Compute apparent magnitude from absolute magnitude and distance (parsecs).
///
/// m = M + 5 log₁₀(d / 10 pc).
#[must_use]
#[inline]
pub fn apparent_magnitude(absolute_mag: f64, distance_pc: f64) -> f64 {
    absolute_mag + distance_modulus(distance_pc)
}

/// Compute absolute magnitude from apparent magnitude and distance (parsecs).
///
/// M = m − 5 log₁₀(d / 10 pc).
#[must_use]
#[inline]
pub fn absolute_magnitude(apparent_mag: f64, distance_pc: f64) -> f64 {
    apparent_mag - distance_modulus(distance_pc)
}

/// Flower (1996) BC_V coefficients for log₁₀ T_eff < 3.70, as corrected and
/// reprinted to 15 digits by Torres (2010, AJ 140, 1158) Table 1.
/// Ordered constant term first. Do not round: Torres notes that truncated
/// coefficients shift BC_V systematically.
const BC_COOL: [f64; 4] = [
    -0.190_537_291_496_456e5,
    0.155_144_866_764_412e5,
    -0.421_278_819_301_717e4,
    0.381_476_328_422_343e3,
];

/// Flower (1996) / Torres (2010) BC_V coefficients for 3.70 ≤ log₁₀ T_eff < 3.90.
const BC_MID: [f64; 5] = [
    -0.370_510_203_809_015e5,
    0.385_672_629_965_804e5,
    -0.150_651_486_316_025e5,
    0.261_724_637_119_416e4,
    -0.170_623_810_323_864e3,
];

/// Flower (1996) / Torres (2010) BC_V coefficients for log₁₀ T_eff ≥ 3.90.
const BC_HOT: [f64; 6] = [
    -0.118_115_450_538_963e6,
    0.137_145_973_583_929e6,
    -0.636_233_812_100_225e5,
    0.147_412_923_562_646e5,
    -0.170_587_278_406_872e4,
    0.788_731_721_804_990e2,
];

/// Evaluate `c[0] + c[1]·x + c[2]·x² + …` by Horner's rule.
#[inline]
fn horner(c: &[f64], x: f64) -> f64 {
    c.iter().rev().fold(0.0, |acc, &k| acc * x + k)
}

/// Bolometric correction BC_V from effective temperature (K).
///
/// Piecewise polynomial in log₁₀(T_eff): the Flower (1996, ApJ 469, 355)
/// calibration with the corrected coefficients of Torres (2010, AJ 140, 1158)
/// Table 1. Three regimes: cool (log T < 3.70), intermediate (3.70–3.90),
/// hot (≥ 3.90). On this scale the Sun has BC_V ≈ −0.08.
///
/// Calibrated for roughly 3,000–50,000 K. Torres notes the fit is poorly
/// constrained for cool stars and breaks down for M dwarfs (too negative by
/// ~1–2 mag). Returns BC such that M_V = M_bol − BC. Returns 0 for
/// non-positive or NaN temperatures.
#[must_use]
pub fn bolometric_correction(temperature_k: f64) -> f64 {
    if temperature_k.is_nan() || temperature_k <= 0.0 {
        return 0.0;
    }
    let lt = temperature_k.log10();

    if lt < 3.70 {
        horner(&BC_COOL, lt)
    } else if lt < 3.90 {
        horner(&BC_MID, lt)
    } else {
        horner(&BC_HOT, lt)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solar_luminosity_roundtrip() {
        // 1 R_sun at T_sun should give ~1 L_sun
        let l = luminosity_solar(1.0, constants::T_SUN);
        assert!(
            (l - 1.0).abs() < 0.02,
            "Solar luminosity: {l}, expected ~1.0"
        );
    }

    #[test]
    fn solar_bolometric_magnitude() {
        let m = absolute_bolometric_magnitude(1.0);
        assert!(
            (m - constants::M_BOL_SUN).abs() < f64::EPSILON,
            "Solar M_bol: {m}, expected {}",
            constants::M_BOL_SUN
        );
    }

    #[test]
    fn magnitude_luminosity_roundtrip() {
        let l_in = 100.0;
        let m = absolute_bolometric_magnitude(l_in);
        let l_out = luminosity_from_abs_bol_mag(m);
        assert!(
            (l_out - l_in).abs() / l_in < 1e-10,
            "Roundtrip: {l_in} → M={m} → {l_out}"
        );
    }

    #[test]
    fn distance_modulus_10pc() {
        // At 10 pc, distance modulus = 0
        let dm = distance_modulus(10.0);
        assert!(dm.abs() < f64::EPSILON, "10 pc modulus: {dm}");
    }

    #[test]
    fn distance_modulus_roundtrip() {
        let d_in = 250.0;
        let dm = distance_modulus(d_in);
        let d_out = distance_from_modulus(dm);
        assert!(
            (d_out - d_in).abs() / d_in < 1e-10,
            "Distance roundtrip: {d_in} → μ={dm} → {d_out}"
        );
    }

    #[test]
    fn apparent_absolute_roundtrip() {
        let abs_mag = 4.83; // Sun
        let dist = 10.0; // 10 pc
        let app = apparent_magnitude(abs_mag, dist);
        let abs_back = absolute_magnitude(app, dist);
        assert!(
            (abs_back - abs_mag).abs() < 1e-10,
            "Magnitude roundtrip: {abs_mag} → m={app} → {abs_back}"
        );
    }

    #[test]
    fn bolometric_correction_sun() {
        // Torres (2010) §3: BC_V,sun = -0.080 on the Flower scale.
        let bc = bolometric_correction(constants::T_SUN);
        assert!((bc - (-0.080)).abs() < 0.005, "Solar BC = {bc}");
    }

    #[test]
    fn bolometric_correction_reference_values() {
        // Reference values evaluated from Torres (2010) Table 1, one per regime.
        for (t, expected) in [
            (4_000.0, -1.1236),  // cool polynomial
            (7_000.0, 0.0307),   // intermediate polynomial
            (10_000.0, -0.2492), // hot polynomial
            (30_000.0, -2.8906), // hot polynomial
        ] {
            let bc = bolometric_correction(t);
            assert!(
                (bc - expected).abs() < 1e-3,
                "BC({t} K) = {bc}, expected {expected}"
            );
        }
    }

    #[test]
    fn bolometric_correction_nearly_continuous_at_boundaries() {
        // Flower's published fits are not exactly continuous: they jump by
        // ~0.022 mag at log T = 3.70 and ~0.003 mag at 3.90.
        for lt in [3.70_f64, 3.90] {
            let t = 10.0_f64.powf(lt);
            let below = bolometric_correction(t * (1.0 - 1e-9));
            let above = bolometric_correction(t * (1.0 + 1e-9));
            assert!(
                (below - above).abs() < 0.03,
                "BC jump at log T = {lt}: {below} vs {above}"
            );
        }
    }

    #[test]
    fn bolometric_correction_hot_and_cool_stars_are_negative() {
        // Most flux leaves the V band at both ends of the temperature scale.
        assert!(bolometric_correction(3_500.0) < -1.0);
        assert!(bolometric_correction(40_000.0) < -3.0);
        assert!(bolometric_correction(f64::NAN).abs() < f64::EPSILON);
        assert!(bolometric_correction(0.0).abs() < f64::EPSILON);
    }

    #[test]
    fn zero_luminosity_returns_infinity() {
        assert!(absolute_bolometric_magnitude(0.0).is_infinite());
    }

    #[test]
    fn zero_distance_returns_neg_infinity() {
        assert!(distance_modulus(0.0).is_infinite());
    }
}
