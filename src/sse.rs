//! Analytic stellar evolution fitting formulae (SSE).
//!
//! A port of the single-star evolution (SSE) package of Hurley, Pols & Tout
//! (2000, MNRAS 315, 543): the ZAMS luminosity and radius fits of Tout et al.
//! (1996, MNRAS 281, 257), main-sequence lifetimes and tracks with the hook,
//! and the post-MS phases — Hertzsprung gap, giant branch, core helium
//! burning, early and thermally pulsing AGB, naked helium stars — through to
//! white dwarfs, neutron stars, black holes and massless remnants.
//!
//! All formulae are parameterised by metallicity Z through ζ = log₁₀(Z/0.02).
//! Valid for M ∈ \[0.1, 100\] M☉ (extrapolated above, as in COSMIC) and
//! Z ∈ \[0.0001, 0.03\].
//!
//! [`evolve`](crate::sse::evolve) integrates SSE with its stellar winds; see
//! [`evolve_with`](crate::sse::evolve_with) for the constant-mass alternative.
//! Use [`SseModel`](crate::sse::SseModel) to evolve many stars of one
//! metallicity without recomputing the coefficients, and
//! [`SseModel::evolve_track`](crate::sse::SseModel::evolve_track) to sample
//! many ages from one integration.
//!
//! ```
//! use tara::sse;
//!
//! let t = sse::timescales(1.0, sse::Z_SUN).unwrap();
//! let red_clump = 0.5 * (t.helium_ignition_myr + t.base_agb_myr) * 1e6;
//! let s = sse::evolve(1.0, sse::Z_SUN, red_clump);
//! assert_eq!(s.phase, sse::SsePhase::CoreHeliumBurning);
//! assert_eq!(s.stellar_type.kw(), 4);
//! ```

use serde::{Deserialize, Serialize};

mod evolv;
mod giant;
mod hrdiag;
mod tables;
mod track;

/// Solar metallicity (mass fraction of metals).
pub const Z_SUN: f64 = 0.02;

/// Metallicity-dependent coefficient: α + βζ + γζ² + δζ³ + εζ⁴.
#[must_use]
#[inline]
fn coeff(c: &[f64; 5], zeta: f64) -> f64 {
    c[0] + zeta * (c[1] + zeta * (c[2] + zeta * (c[3] + zeta * c[4])))
}

/// Compute ζ = log₁₀(Z / 0.02).
#[must_use]
#[inline]
fn zeta(z: f64) -> f64 {
    (z / Z_SUN).log10()
}

// ── Tout et al. (1996) Table 1 — ZAMS luminosity coefficients ────────────

const A1: [f64; 5] = [
    0.397_041_70,
    -0.329_135_74,
    0.347_766_88,
    0.374_708_51,
    0.090_119_15,
];
const A2: [f64; 5] = [
    8.527_626_00,
    -24.412_259_73,
    56.435_971_07,
    37.061_525_75,
    5.456_240_60,
];
const A3: [f64; 5] = [
    0.000_255_46,
    -0.001_234_61,
    -0.000_232_46,
    0.000_455_19,
    0.000_161_76,
];
const A4: [f64; 5] = [
    5.432_889_00,
    -8.621_578_06,
    13.442_020_49,
    14.515_841_35,
    3.397_930_84,
];
const A5: [f64; 5] = [
    5.563_579_00,
    -10.323_452_24,
    19.443_229_80,
    18.973_613_47,
    4.169_030_97,
];
const A6: [f64; 5] = [
    0.788_660_60,
    -2.908_709_42,
    6.547_135_31,
    4.056_066_57,
    0.532_873_22,
];
const A7: [f64; 5] = [
    0.005_866_85,
    -0.017_042_37,
    0.038_723_48,
    0.025_700_41,
    0.003_833_76,
];

// ── Tout et al. (1996) Table 2 — ZAMS radius coefficients ────────────────

const A8: [f64; 5] = [
    1.715_359_00,
    0.622_462_12,
    -0.925_577_61,
    -1.169_969_66,
    -0.306_314_91,
];
const A9: [f64; 5] = [
    6.597_788_00,
    -0.424_500_44,
    -12.133_394_27,
    -10.735_094_84,
    -2.514_870_77,
];
const A10: [f64; 5] = [
    10.088_550_00,
    -7.117_270_86,
    -31.671_194_79,
    -24.248_483_22,
    -5.336_089_72,
];
const A11: [f64; 5] = [
    1.012_495_00,
    0.326_996_90,
    -0.009_234_18,
    -0.038_768_58,
    -0.004_127_50,
];
const A12: [f64; 5] = [
    0.074_901_66,
    0.024_104_13,
    0.072_336_64,
    0.030_404_67,
    0.001_977_41,
];
const A13: [f64; 5] = [0.010_774_22, 0.0, 0.0, 0.0, 0.0];
const A14: [f64; 5] = [
    3.082_234_00,
    0.944_720_50,
    -2.152_008_82,
    -2.492_194_96,
    -0.638_487_38,
];
const A15: [f64; 5] = [
    17.847_780_00,
    -7.453_456_90,
    -48.960_668_56,
    -40.053_861_35,
    -9.093_318_16,
];
const A16: [f64; 5] = [
    0.000_225_82,
    -0.001_868_99,
    0.003_887_83,
    0.001_424_02,
    -0.000_076_71,
];

/// ZAMS luminosity (L☉) from mass (M☉) and metallicity Z.
///
/// Tout et al. (1996) Eq. 1. Valid for M ∈ \[0.1, 100\] M☉, Z ∈ \[0.0001, 0.03\].
#[must_use]
pub fn zams_luminosity(mass: f64, z: f64) -> f64 {
    if mass <= 0.0 {
        return 0.0;
    }
    let ze = zeta(z.clamp(0.0001, 0.03));
    let a1 = coeff(&A1, ze);
    let a2 = coeff(&A2, ze);
    let a3 = coeff(&A3, ze);
    let a4 = coeff(&A4, ze);
    let a5 = coeff(&A5, ze);
    let a6 = coeff(&A6, ze);
    let a7 = coeff(&A7, ze);

    let m55 = mass.powf(5.5);
    let m11 = mass.powi(11);
    let m3 = mass.powi(3);
    let m5 = mass.powi(5);
    let m7 = mass.powi(7);
    let m8 = mass.powi(8);
    let m95 = mass.powf(9.5);

    let num = a1 * m55 + a2 * m11;
    let den = a3 + m3 + a4 * m5 + a5 * m7 + a6 * m8 + a7 * m95;

    if den <= 0.0 { 0.0 } else { num / den }
}

/// ZAMS radius (R☉) from mass (M☉) and metallicity Z.
///
/// Tout et al. (1996) Eq. 2. Valid for M ∈ \[0.1, 100\] M☉, Z ∈ \[0.0001, 0.03\].
#[must_use]
pub fn zams_radius(mass: f64, z: f64) -> f64 {
    if mass <= 0.0 {
        return 0.0;
    }
    let ze = zeta(z.clamp(0.0001, 0.03));
    let a8 = coeff(&A8, ze);
    let a9 = coeff(&A9, ze);
    let a10 = coeff(&A10, ze);
    let a11 = coeff(&A11, ze);
    let a12 = coeff(&A12, ze);
    let a13 = coeff(&A13, ze);
    let a14 = coeff(&A14, ze);
    let a15 = coeff(&A15, ze);
    let a16 = coeff(&A16, ze);

    let m25 = mass.powf(2.5);
    let m65 = mass.powf(6.5);
    let m11 = mass.powi(11);
    let m19 = mass.powi(19);
    let m195 = mass.powf(19.5);
    let m2 = mass * mass;
    let m85 = mass.powf(8.5);
    let m185 = mass.powf(18.5);

    let num = a8 * m25 + a9 * m65 + a10 * m11 + a11 * m19 + a12 * m195;
    let den = a13 + a14 * m2 + a15 * m85 + m185 + a16 * m195;

    if den <= 0.0 { 0.0 } else { num / den }
}

/// ZAMS effective temperature (K) from mass and metallicity.
///
/// Derived from L_ZAMS and R_ZAMS via Stefan-Boltzmann:
/// T = T☉ × (L/L☉)^0.25 / (R/R☉)^0.5.
#[must_use]
pub fn zams_temperature(mass: f64, z: f64) -> f64 {
    let l = zams_luminosity(mass, z);
    let r = zams_radius(mass, z);
    if l <= 0.0 || r <= 0.0 {
        return 0.0;
    }
    crate::constants::T_SUN * l.powf(0.25) / r.sqrt()
}

/// ZAMS properties: (luminosity L☉, radius R☉, temperature K).
///
/// Convenience function returning all three ZAMS anchors.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
pub struct ZamsProperties {
    /// Luminosity in solar luminosities.
    pub luminosity_solar: f64,
    /// Radius in solar radii.
    pub radius_solar: f64,
    /// Effective temperature in Kelvin.
    pub temperature_k: f64,
}

/// Compute all ZAMS properties for a given mass and metallicity.
#[must_use]
pub fn zams_properties(mass: f64, z: f64) -> ZamsProperties {
    let luminosity_solar = zams_luminosity(mass, z);
    let radius_solar = zams_radius(mass, z);
    let temperature_k = if luminosity_solar > 0.0 && radius_solar > 0.0 {
        crate::constants::T_SUN * luminosity_solar.powf(0.25) / radius_solar.sqrt()
    } else {
        0.0
    };
    ZamsProperties {
        luminosity_solar,
        radius_solar,
        temperature_k,
    }
}

// ── HPT00 — t_BGB coefficients (from xt data, 4-term polys padded to 5) ──

/// a17: xt(1..4)
const A17: [f64; 5] = [1.593_890e3, 2.053_038e3, 1.231_226e3, 2.327_785e2, 0.0];
/// a18: xt(5..8)
const A18: [f64; 5] = [2.706_708e3, 1.483_131e3, 5.772_723e2, 7.411_230e1, 0.0];
/// a19: xt(9..12)
const A19: [f64; 5] = [1.466_143e2, -1.048_442e2, -6.795_374e1, -1.391_127e1, 0.0];
/// a20: xt(13..16)
const A20: [f64; 5] = [4.141_960e-2, 4.564_888e-2, 2.958_542e-2, 5.571_483e-3, 0.0];
/// a21: constant xt(17)
const A21_CONST: f64 = 3.426_349e-1;

// ── HPT00 — t_hook coefficients (from xt data) ──────────────────────────

/// a22: xt(18..21)
const A22: [f64; 5] = [1.949_814e1, 1.758_178e0, -6.008_212e0, -4.470_533e0, 0.0];
/// a23: constant xt(22)
const A23_CONST: f64 = 4.903_830e0;
/// a24: xt(23..26)
const A24: [f64; 5] = [
    5.212_154e-2,
    3.166_411e-2,
    -2.750_074e-3,
    -2.271_549e-3,
    0.0,
];
/// a25: xt(27..30)
const A25: [f64; 5] = [1.312_179e0, -3.294_936e-1, 9.231_860e-2, 2.610_989e-2, 0.0];
/// a26: constant xt(31)
const A26_CONST: f64 = 8.073_972e-1;

/// Time to the base of the giant branch (Myr).
///
/// HPT00 Eq. 4. This is the total hydrogen-exhaustion timescale.
/// Valid for M ∈ \[0.1, 100\] M☉.
#[must_use]
pub fn t_bgb(mass: f64, z: f64) -> f64 {
    if mass <= 0.0 {
        return 0.0;
    }
    let ze = zeta(z.clamp(0.0001, 0.03));
    let a17 = coeff(&A17, ze);
    let a18 = coeff(&A18, ze);
    let a19 = coeff(&A19, ze);
    let a20 = coeff(&A20, ze);

    let m2 = mass * mass;
    let m4 = m2 * m2;
    let m55 = mass.powf(5.5);
    let m7 = m4 * m2 * mass;

    let num = a17 + a18 * m4 + a19 * m55 + m7;
    let den = a20 * m2 + A21_CONST * m7;

    if den <= 0.0 { 0.0 } else { num / den }
}

/// Hook-time fraction μ = t_hook / t_BGB (SSE `thookf`, HPT00 Eq. 7).
#[must_use]
fn thook_fraction(mass: f64, ze: f64) -> f64 {
    let a22 = coeff(&A22, ze);
    let a24 = coeff(&A24, ze);
    let a25 = coeff(&A25, ze);
    let x1 = a22 / mass.powf(A23_CONST);
    let x2 = a24 + a25 / mass.powf(A26_CONST);
    (1.0 - 0.01 * x1.max(x2)).max(0.5)
}

/// Minimum MS fraction x of t_BGB (SSE `zpars(8)`), so t_MS = max(x, μ)·t_BGB.
#[must_use]
fn tms_floor_fraction(z: f64) -> f64 {
    let low_z = (0.98 - (100.0 / 7.0) * (z - 0.001)).min(0.99);
    (0.95 - (10.0 / 3.0) * (z - 0.01)).max(low_z).max(0.95)
}

/// Main-sequence lifetime (Myr).
///
/// HPT00 Eqs. 5–7 as implemented in SSE: t_MS = max(x, μ) · t_BGB, where
/// μ = t_hook / t_BGB is the hook fraction and x ∈ \[0.95, 0.99\] is a
/// metallicity-dependent floor, so t_MS ≤ t_BGB.
#[must_use]
pub fn ms_lifetime_myr(mass: f64, z: f64) -> f64 {
    let t = t_bgb(mass, z);
    if t <= 0.0 {
        return 0.0;
    }
    let z = z.clamp(0.0001, 0.03);
    thook_fraction(mass, zeta(z)).max(tms_floor_fraction(z)) * t
}

/// Main-sequence lifetime (years).
///
/// Convenience wrapper around [`ms_lifetime_myr`] returning years.
#[must_use]
#[inline]
pub fn ms_lifetime(mass: f64, z: f64) -> f64 {
    ms_lifetime_myr(mass, z) * 1e6
}

// ── HPT00 — L_TMS coefficients (from xl data) ───────────────────────────

/// xl(1..5) → raw a27 before multiply
const XL_A27R: [f64; 5] = [
    1.031_538e0,
    -2.434_480e-1,
    7.732_821e0,
    6.460_705e0,
    1.374_484e0,
];
/// xl(6..10) → raw a28 before multiply
const XL_A28R: [f64; 5] = [
    1.043_715e0,
    -1.577_474e0,
    -5.168_234e0,
    -5.596_506e0,
    -1.299_394e0,
];
/// xl(11..14) → a29 (4-term)
const XL_A29: [f64; 5] = [7.859_573e2, -8.542_048e0, -2.642_511e1, -9.585_707e0, 0.0];
/// xl(15..19) → a30 (multiplier for a27, a28)
const XL_A30: [f64; 5] = [
    3.858_911e3,
    2.459_681e3,
    -7.630_093e1,
    -3.486_057e2,
    -4.861_703e1,
];
/// xl(20..23) → a31 (4-term)
const XL_A31: [f64; 5] = [2.888_720e2, 2.952_979e2, 1.850_341e2, 3.797_254e1, 0.0];
/// xl(24..27) → a32 (4-term)
const XL_A32: [f64; 5] = [7.196_580e0, 5.613_746e-1, 3.805_871e-1, 8.398_728e-2, 0.0];

/// Terminal main-sequence luminosity L_TMS (L☉).
///
/// HPT00 Eq. 8. The luminosity at the end of core hydrogen burning.
#[must_use]
pub fn tms_luminosity(mass: f64, z: f64) -> f64 {
    if mass <= 0.0 {
        return 0.0;
    }
    let ze = zeta(z.clamp(0.0001, 0.03));
    let a30 = coeff(&XL_A30, ze);
    // a27 and a28 are multiplied by a30 (see zcnsts.f)
    let a27 = coeff(&XL_A27R, ze) * a30;
    let a28 = coeff(&XL_A28R, ze) * a30;
    let a29 = coeff(&XL_A29, ze);
    let a31 = coeff(&XL_A31, ze);
    let a32 = coeff(&XL_A32, ze);

    let num = a27 * mass.powi(3) + a28 * mass.powi(4) + a29 * mass.powf(a32 + 1.8);
    let den = a30 + a31 * mass.powi(5) + mass.powf(a32);

    if den <= 0.0 { 0.0 } else { num / den }
}

// ── HPT00 — R_TMS coefficients (from xr data) ───────────────────────────

// Low-mass branch (M <= a62): R_TMS = max(1.5*R_ZAMS, (a52+a53*M^a55)/(a54+M^a56))

/// xr(1..5) → raw a52 before multiply by a54
const XR_A52R: [f64; 5] = [
    2.187_715e-1,
    -2.154_437e0,
    -3.768_678e0,
    -1.975_518e0,
    -3.021_475e-1,
];
/// xr(6..10) → raw a53 before multiply by a54
const XR_A53R: [f64; 5] = [
    1.466_440e0,
    1.839_725e0,
    6.442_199e0,
    4.023_635e0,
    6.957_529e-1,
];
/// xr(11..15) → a54 (also multiplier for a52, a53)
const XR_A54: [f64; 5] = [
    2.652_091e1,
    8.178_458e1,
    1.156_058e2,
    7.633_811e1,
    1.950_698e1,
];
/// xr(16..19) → a55 (4-term)
const XR_A55: [f64; 5] = [1.472_103e0, -2.947_609e0, -3.312_828e0, -9.945_065e-1, 0.0];
/// xr(20..23) → a56 (4-term)
const XR_A56: [f64; 5] = [3.071_048e0, -5.679_941e0, -9.745_523e0, -3.594_543e0, 0.0];

// High-mass branch (M >= a62+0.1): R_TMS = (a57*M^3+a58*M^a61+a59*M^(a61+1.5))/(a60+M^5)

/// xr(24) → a57 constant
const XR_A57: f64 = -8.672_073e-2;
/// xr(25..28) → a58 (4-term)
const XR_A58: [f64; 5] = [2.617_890e0, 1.019_135e0, -3.292_551e-2, -7.445_123e-2, 0.0];
/// xr(29..32) → a59 (4-term)
const XR_A59: [f64; 5] = [1.075_567e-2, 1.773_287e-2, 9.610_479e-3, 1.732_469e-3, 0.0];
/// xr(33..36) → a60 (4-term)
const XR_A60: [f64; 5] = [1.476_246e0, 1.899_331e0, 1.195_010e0, 3.035_051e-1, 0.0];
/// xr(37..39) → a61 (3-term)
const XR_A61: [f64; 5] = [5.502_535e0, -6.601_663e-2, 9.968_707e-2, 3.599_801e-2, 0.0];

/// Compute the mass threshold a62 separating low/high-mass R_TMS branches.
#[must_use]
fn rtms_mass_threshold(z: f64) -> f64 {
    let lz = z.log10();
    let x = 0.1461 + 0.1237 * (lz + 2.0);
    let inner = 0.1461_f64.min(x).max(0.097);
    let outer = (0.097 - 0.1072 * (lz + 3.0)).max(inner);
    10.0_f64.powf(outer)
}

/// Low-mass R_TMS branch: (a52 + a53*M^a55) / (a54 + M^a56).
#[must_use]
fn rtms_low_mass(mass: f64, ze: f64) -> f64 {
    let a54 = coeff(&XR_A54, ze);
    let a52 = coeff(&XR_A52R, ze) * a54;
    let a53 = coeff(&XR_A53R, ze) * a54;
    let a55 = coeff(&XR_A55, ze);
    let a56 = coeff(&XR_A56, ze);

    let num = a52 + a53 * mass.powf(a55);
    let den = a54 + mass.powf(a56);
    if den <= 0.0 { 0.0 } else { num / den }
}

/// High-mass R_TMS branch: (a57*M^3 + a58*M^a61 + a59*M^(a61+1.5)) / (a60 + M^5).
#[must_use]
fn rtms_high_mass(mass: f64, ze: f64) -> f64 {
    let a58 = coeff(&XR_A58, ze);
    let a59 = coeff(&XR_A59, ze);
    let a60 = coeff(&XR_A60, ze);
    let a61 = coeff(&XR_A61, ze);

    let num = XR_A57 * mass.powi(3) + a58 * mass.powf(a61) + a59 * mass.powf(a61 + 1.5);
    let den = a60 + mass.powi(5);
    if den <= 0.0 { 0.0 } else { num / den }
}

/// Terminal main-sequence radius R_TMS (R☉).
///
/// HPT00 Eq. 9 (SSE `rtmsf`). Piecewise formula with three branches:
/// - M ≤ a62: low-mass rational function, floored at 1.5 × R_ZAMS
/// - M ≥ a62 + 0.1: high-mass rational function
/// - a62 < M < a62 + 0.1: linear interpolation between branches
///
/// Above 200 M☉ at Z < 0.0008 the fit turns over (and goes negative near
/// 240 M☉), so, as in COSMIC, R_TMS is extrapolated linearly from 199–200 M☉.
/// Because that line also dives (it crosses zero near 245 M☉ at
/// Z = 10⁻⁴), the extrapolated value is floored at R_ZAMS.
#[must_use]
pub fn tms_radius(mass: f64, z: f64) -> f64 {
    if mass <= 0.0 {
        return 0.0;
    }
    let z_clamped = z.clamp(0.0001, 0.03);
    if mass <= 200.0 || z_clamped >= 0.0008 {
        return tms_radius_sse(mass, z_clamped);
    }
    let r200 = tms_radius_sse(200.0, z_clamped);
    let r199 = tms_radius_sse(199.0, z_clamped);
    (r200 + (r200 - r199) * (mass - 200.0)).max(zams_radius(mass, z_clamped))
}

/// SSE `rtmsf` without extrapolation; `z` must already be clamped.
fn tms_radius_sse(mass: f64, z: f64) -> f64 {
    let ze = zeta(z);
    let a62 = rtms_mass_threshold(z);
    let m2 = a62 + 0.1;
    if mass <= a62 {
        rtms_low_mass(mass, ze).max(1.5 * zams_radius(mass, z))
    } else if mass >= m2 {
        rtms_high_mass(mass, ze)
    } else {
        // Linear interpolation across the transition (SSE a63 → a64)
        let r_at_a62 = rtms_low_mass(a62, ze);
        let r_at_m2 = rtms_high_mass(m2, ze);
        r_at_a62 + ((r_at_m2 - r_at_a62) / 0.1) * (mass - a62)
    }
}

/// TMS effective temperature (K) from mass and metallicity.
///
/// Derived from L_TMS and R_TMS via Stefan-Boltzmann.
#[must_use]
pub fn tms_temperature(mass: f64, z: f64) -> f64 {
    let l = tms_luminosity(mass, z);
    let r = tms_radius(mass, z);
    if l <= 0.0 || r <= 0.0 {
        return 0.0;
    }
    crate::constants::T_SUN * l.powf(0.25) / r.sqrt()
}

// ── HPT00 — MS interpolation coefficients ────────────────────────────────

// Lalpha coefficients: msp(33)–msp(42)
/// xl(28..31) → a33
const XL_A33: [f64; 5] = [
    2.321_400e-1,
    1.828_075e-3,
    -2.232_007e-2,
    -3.378_734e-3,
    0.0,
];
/// xl(32..35) → a34
const XL_A34: [f64; 5] = [1.163_659e-2, 3.427_682e-3, 1.421_393e-3, -3.710_666e-3, 0.0];
/// xl(36..39) → a35
const XL_A35: [f64; 5] = [
    1.048_020e-2,
    -1.231_921e-2,
    -1.686_860e-2,
    -4.234_354e-3,
    0.0,
];
/// xl(40..43) → a36
const XL_A36: [f64; 5] = [
    1.555_590e0,
    -3.223_927e-1,
    -5.197_429e-1,
    -1.066_441e-1,
    0.0,
];

// Lbeta coefficients: msp(43)–msp(46)
/// xl(44..48) → a43
const XL_A43: [f64; 5] = [
    3.855_707e-1,
    -6.104_166e-1,
    5.676_742e0,
    1.060_894e1,
    5.284_014e0,
];
/// xl(49..53) → a44
const XL_A44: [f64; 5] = [
    3.579_064e-1,
    -6.442_936e-1,
    5.494_644e0,
    1.054_952e1,
    5.280_991e0,
];
/// xl(54..56) → a45
const XL_A45: [f64; 5] = [9.587_587e-1, 8.777_464e-1, 2.017_321e-1, 0.0, 0.0];

// Lhook coefficients: msp(47)–msp(51)
/// xl(57..60) → a47
const XL_A47: [f64; 5] = [1.910_302e-1, 1.158_624e-1, 3.348_990e-2, 2.599_706e-3, 0.0];
/// xl(61..64) → a48
const XL_A48: [f64; 5] = [
    3.931_056e-1,
    7.277_637e-2,
    -1.366_593e-1,
    -4.508_946e-2,
    0.0,
];
/// xl(65..68) → a49
const XL_A49: [f64; 5] = [3.267_776e-1, 1.204_424e-1, 9.988_332e-2, 2.455_361e-2, 0.0];
/// xl(69..72) → a50
const XL_A50: [f64; 5] = [5.990_212e-1, 5.570_264e-2, 6.207_626e-2, 1.777_283e-2, 0.0];

// Ralpha coefficients: msp(65)–msp(76) — from xr(41..64)
/// xr(41..44) → a65
const XR_A65: [f64; 5] = [
    4.907_546e-1,
    -1.683_928e-1,
    -3.108_742e-1,
    -7.202_918e-2,
    0.0,
];
/// xr(45..48) → a66
const XR_A66: [f64; 5] = [4.537_070e0, -4.465_455e0, -1.612_690e0, -1.623_246e0, 0.0];
/// xr(49..52) → a67
const XR_A67: [f64; 5] = [1.796_220e0, 2.814_020e-1, 1.423_325e0, 3.421_036e-1, 0.0];
/// xr(53..56) → a68
const XR_A68: [f64; 5] = [2.256_216e0, 3.773_400e-1, 1.537_867e0, 4.396_373e-1, 0.0];
/// xr(57..61) → a69
const XR_A69: [f64; 5] = [
    1.564_231e-3,
    1.653_042e-3,
    -4.439_786e-3,
    -4.951_011e-3,
    -1.216_530e-3,
];
/// xr(62..64) → a72
const XR_A72: [f64; 5] = [5.210_157e0, -4.143_695e0, -2.120_870e0, 0.0, 0.0];

// Rbeta coefficients: msp(77)–msp(82) — from xr(65..83)
/// xr(65..68) → a77
const XR_A77: [f64; 5] = [
    1.071_489e0,
    -1.164_852e-1,
    -8.623_831e-2,
    -1.582_349e-2,
    0.0,
];
/// xr(69..72) → a78
const XR_A78: [f64; 5] = [7.108_492e-1, 7.935_927e-1, 3.926_983e-1, 3.622_146e-2, 0.0];
/// xr(73..76) → a79
const XR_A79: [f64; 5] = [
    3.478_514e0,
    -2.585_474e-2,
    -1.512_955e-2,
    -2.833_691e-3,
    0.0,
];
/// xr(77..80) → a80
const XR_A80: [f64; 5] = [3.969_331e-3, 4.539_076e-3, 1.720_906e-3, 1.897_857e-4, 0.0];
/// xr(81..83) → a81. SSE: xr(81) + ζ(xr(82) + ζ·ζ·xr(83)), so xr(83) is the ζ³ term.
const XR_A81: [f64; 5] = [9.132_108e-1, -1.653_695e-1, 0.0, 3.636_784e-2, 0.0];

// Rgamma coefficients — from xr(84..103), computed via complex zcnsts.f logic.
// These are computed inline in rgamma() rather than as const arrays because
// msp(83)–msp(89) involve min/max chains that depend on ζ non-polynomially.

/// xr(84..87)
const XR84: [f64; 4] = [1.192_334e-2, 1.083_057e-2, 1.230_969e0, 1.551_656e0];
/// xr(88..91)
const XR88: [f64; 4] = [-1.668_868e-1, 5.818_123e-1, -1.105_027e1, -1.668_070e1];
/// xr(92..95)
const XR92: [f64; 4] = [7.615_495e-1, 1.068_243e-1, -2.011_333e-1, -9.371_415e-2];
/// xr(96..98)
const XR96: [f64; 3] = [-1.015_564e-1, -2.161_264e-1, -5.182_516e-2];
/// xr(99..101)
const XR99: [f64; 3] = [-3.868_776e-1, -5.457_078e-1, -1.463_472e-1];
/// xr(102..103)
const XR102: [f64; 2] = [9.409_838e0, 1.522_928e0];

// Rhook coefficients — from xr(104..119)
/// xr(104..107) → a90
const XR_A90: [f64; 5] = [7.330_122e-1, 5.192_827e-1, 2.316_416e-1, 8.346_941e-3, 0.0];
/// xr(108..111) → a91
const XR_A91: [f64; 5] = [
    1.172_768e0,
    -1.209_262e-1,
    -1.193_023e-1,
    -2.859_837e-2,
    0.0,
];
/// xr(112..115) → a92
const XR_A92: [f64; 5] = [
    3.982_622e-1,
    -2.296_279e-1,
    -2.262_539e-1,
    -5.219_837e-2,
    0.0,
];
/// xr(116..119) → a93
const XR_A93: [f64; 5] = [
    3.571_038e0,
    -2.223_625e-2,
    -2.611_794e-2,
    -6.359_648e-3,
    0.0,
];

// ── MS interpolation helper functions ────────────────────────────────────

/// Luminosity alpha coefficient (HPT00).
#[must_use]
fn lalpha(mass: f64, ze: f64, z: f64) -> f64 {
    let a33 = coeff(&XL_A33, ze);
    let a34 = coeff(&XL_A34, ze);
    let a35 = coeff(&XL_A35, ze);
    let a36 = coeff(&XL_A36, ze);
    let a39 = (0.0977 - ze * (0.231 + 0.0753 * ze)).max(0.145);
    let a40 = (0.24 + ze * (0.18 + 0.595 * ze)).min(0.306 + 0.053 * ze);
    let a41 = (0.33 + ze * (0.132 + 0.218 * ze)).min(0.3625 + 0.062 * ze);
    let mut a37 = (1.1064 + ze * (0.415 + 0.18 * ze)).max(0.9);
    let mut a38 = (1.19 + ze * (0.377 + 0.176 * ze)).max(1.0);
    if z > 0.01 {
        a37 = a37.min(1.0);
        a38 = a38.min(1.1);
    }
    let a42 = (a33 + a34 * 2.0_f64.powf(a36)) / (2.0_f64.powf(0.4) + a35 * 2.0_f64.powf(1.9));

    if mass >= 2.0 {
        (a33 + a34 * mass.powf(a36)) / (mass.powf(0.4) + a35 * mass.powf(1.9))
    } else if mass <= 0.5 {
        a39
    } else if mass <= 0.7 {
        a39 + ((0.3 - a39) / 0.2) * (mass - 0.5)
    } else if mass <= a37 {
        0.3 + ((a40 - 0.3) / (a37 - 0.7)) * (mass - 0.7)
    } else if mass <= a38 {
        a40 + ((a41 - a40) / (a38 - a37)) * (mass - a37)
    } else {
        a41 + ((a42 - a41) / (2.0 - a38)) * (mass - a38)
    }
}

/// Luminosity beta coefficient (HPT00).
#[must_use]
fn lbeta(mass: f64, ze: f64) -> f64 {
    let a43 = coeff(&XL_A43, ze);
    let a44 = coeff(&XL_A44, ze);
    let a45 = coeff(&XL_A45, ze);
    let a46 = {
        let v = (1.5135 + 0.3769 * ze).min(1.4);
        (0.6355 - 0.4192 * ze).max(1.25_f64.max(v))
    };

    let mut b = a43 - a44 * mass.powf(a45);
    b = b.max(0.0);
    if mass > a46 && b > 0.0 {
        let a1 = a43 - a44 * a46.powf(a45);
        b = (a1 - 10.0 * a1 * (mass - a46)).max(0.0);
    }
    b
}

/// Luminosity eta exponent (HPT00).
#[must_use]
fn leta(mass: f64, ze: f64) -> f64 {
    let a97 = if ze > (0.0009_f64 / Z_SUN).log10() {
        10.0
    } else {
        20.0
    };
    let eta = if mass <= 1.0 {
        10.0
    } else if mass >= 1.1 {
        20.0
    } else {
        10.0 + 100.0 * (mass - 1.0)
    };
    eta.min(a97)
}

/// Luminosity hook perturbation δ_L (HPT00).
#[must_use]
fn lhook(mass: f64, ze: f64) -> f64 {
    let a47 = coeff(&XL_A47, ze);
    let a48 = coeff(&XL_A48, ze);
    let a49 = coeff(&XL_A49, ze);
    let a50 = coeff(&XL_A50, ze);
    let a51 = {
        let v = (1.5135 + 0.3769 * ze).min(1.4);
        (0.6355 - 0.4192 * ze).max(1.25_f64.max(v))
    };
    // zpars(1) = Mhook
    let mhook = mhook(ze);

    if mass <= mhook {
        0.0
    } else if mass >= a51 {
        (a47 / mass.powf(a48)).min(a49 / mass.powf(a50))
    } else {
        let a2 = (a47 / a51.powf(a48)).min(a49 / a51.powf(a50));
        a2 * ((mass - mhook) / (a51 - mhook)).powf(0.4)
    }
}

/// Radius alpha coefficient (HPT00).
#[must_use]
fn ralpha(mass: f64, ze: f64) -> f64 {
    let a65 = coeff(&XR_A65, ze);
    let a66 = coeff(&XR_A66, ze);
    let a67 = coeff(&XR_A67, ze);
    let a68 = coeff(&XR_A68, ze);
    let a69 = coeff(&XR_A69, ze);
    let a72 = coeff(&XR_A72, ze);
    let a73 = (0.0843 - ze * (0.0475 + 0.0352 * ze)).max(0.065);
    let a74 = {
        let v = 0.0736 + ze * (0.0749 + 0.04426 * ze);
        let lz = ze + Z_SUN.log10(); // log10(z) = ζ + log10(Z_SUN)
        if lz < (0.004_f64).log10() {
            v.min(0.055)
        } else {
            v
        }
    };
    let a70 = (1.116 + 0.166 * ze).clamp(0.9, 1.0);
    let a71 = {
        let v = (1.477 + 0.296 * ze).max((-0.308 - 1.046 * ze).min(1.6));
        (0.8 - 2.0 * ze).min(v).max(0.8)
    };
    let mut a75 = (0.136 + 0.0352 * ze).clamp(0.091, 0.121);
    let a76 = (a65 * a71.powf(a67)) / (a66 + a71.powf(a68));
    // SSE zcnsts.f: if a70 > a71 (Z ≳ 0.016) collapse the a70–a71 segment.
    let a70 = if a70 > a71 {
        a75 = a76;
        a71
    } else {
        a70
    };

    if mass <= 0.5 {
        a73
    } else if mass <= 0.65 {
        a73 + ((a74 - a73) / 0.15) * (mass - 0.5)
    } else if mass <= a70 {
        a74 + ((a75 - a74) / (a70 - 0.65)) * (mass - 0.65)
    } else if mass <= a71 {
        a75 + ((a76 - a75) / (a71 - a70)) * (mass - a70)
    } else if mass <= a72 {
        (a65 * mass.powf(a67)) / (a66 + mass.powf(a68))
    } else {
        let a5 = (a65 * a72.powf(a67)) / (a66 + a72.powf(a68));
        a5 + a69 * (mass - a72)
    }
}

/// Radius beta coefficient (HPT00).
#[must_use]
fn rbeta(mass: f64, ze: f64, z: f64) -> f64 {
    let a77 = coeff(&XR_A77, ze);
    let a78 = coeff(&XR_A78, ze);
    let a79 = coeff(&XR_A79, ze);
    let a80 = coeff(&XR_A80, ze);
    let a81 = {
        let v = coeff(&XR_A81, ze);
        if z > 0.01 { v.max(0.95) } else { v }
    };
    let a82 = (1.6 + ze * (0.764 + 0.3322 * ze)).clamp(1.4, 1.6);

    let b = if mass <= 1.0 {
        1.06
    } else if mass <= a82 {
        1.06 + ((a81 - 1.06) / (a82 - 1.0)) * (mass - 1.0)
    } else if mass <= 2.0 {
        let b2 = (a77 * 2.0_f64.powf(3.5)) / (a78 + 2.0_f64.powf(a79));
        a81 + ((b2 - a81) / (2.0 - a82)) * (mass - a82)
    } else if mass <= 16.0 {
        (a77 * mass.powf(3.5)) / (a78 + mass.powf(a79))
    } else {
        let b3 = (a77 * 16.0_f64.powf(3.5)) / (a78 + 16.0_f64.powf(a79));
        b3 + a80 * (mass - 16.0)
    };
    b - 1.0
}

/// Compute Rgamma metallicity-dependent coefficients (msp 83–89).
#[must_use]
fn rgamma_coeffs(ze: f64) -> (f64, f64, f64, f64, f64, f64, f64) {
    let a83 = (XR84[0] + ze * (XR84[1] + ze * (XR84[2] + ze * XR84[3])))
        .max(XR96[0] + ze * (XR96[1] + ze * XR96[2]));

    let a84 = (XR88[0] + ze * (XR88[1] + ze * (XR88[2] + ze * XR88[3])))
        .min(0.0)
        .max(XR99[0] + ze * (XR99[1] + ze * XR99[2]));

    let a85_raw = XR92[0] + ze * (XR92[1] + ze * (XR92[2] + ze * XR92[3]));
    let a85 = a85_raw.min(7.454 + 9.046 * ze).max(0.0);

    let a86 = (XR102[0] + ze * XR102[1]).min((-13.3 - 18.6 * ze).max(2.0));
    let a87 = (2.493 + 1.1475 * ze).clamp(0.4, 1.5);

    let a88_raw = (0.8109 - 0.6282 * ze).clamp(1.0, 1.27);
    let a88 = a88_raw.max(0.6355 - 0.4192 * ze);

    let a89 = (-0.2711 - ze * (0.5756 + 0.0838 * ze)).max(5.855_420e-2);

    (a83, a84, a85, a86, a87, a88, a89)
}

/// Radius gamma coefficient (HPT00).
///
/// Non-zero only for stars near M ~ 1 M☉. Provides a τ⁴⁰ correction
/// to the radius interpolation that models the brief radius contraction
/// at the end of the MS for solar-mass stars.
#[must_use]
fn rgamma(mass: f64, ze: f64) -> f64 {
    let (a83, a84, a85, a86, a87, a88, a89) = rgamma_coeffs(ze);

    if mass > a88 + 0.1 {
        return 0.0;
    }

    let m1 = 1.0;
    let b1 = (a83 + a84 * (m1 - a85).abs().powf(a86)).max(0.0);

    let g = if mass <= m1 {
        a83 + a84 * (mass - a85).abs().powf(a86)
    } else if mass <= a88 {
        let denom = a88 - m1;
        if denom <= 0.0 {
            b1
        } else {
            b1 + (a89 - b1) * ((mass - m1) / denom).powf(a87)
        }
    } else {
        // Transition: a88 < mass <= a88 + 0.1
        let b1_adj = if a88 > m1 { a89 } else { b1 };
        b1_adj - 10.0 * b1_adj * (mass - a88)
    };

    g.max(0.0)
}

/// Radius hook perturbation δ_R (HPT00).
#[must_use]
fn rhook(mass: f64, ze: f64) -> f64 {
    let a90 = coeff(&XR_A90, ze);
    let a91 = coeff(&XR_A91, ze);
    let a92 = coeff(&XR_A92, ze);
    let a93 = coeff(&XR_A93, ze);
    let a94 = (1.9848 + ze * (1.1386 + 0.3564 * ze)).clamp(1.1, 1.25);
    let a95 = 0.063 + ze * (0.0481 + 0.00984 * ze);
    let a96 = (1.2 + 2.45 * ze).clamp(0.45, 1.3);

    let mhook = mhook(ze);

    if mass <= mhook {
        0.0
    } else if mass <= a94 {
        let denom = a94 - mhook;
        if denom <= 0.0 {
            0.0
        } else {
            a95 * ((mass - mhook) / denom).sqrt()
        }
    } else if mass <= 2.0 {
        let b2 =
            (a90 + a91 * 2.0_f64.powf(3.5)) / (a92 * 2.0_f64.powi(3) + 2.0_f64.powf(a93)) - 1.0;
        let denom = 2.0 - a94;
        if denom <= 0.0 {
            a95
        } else {
            a95 + (b2 - a95) * ((mass - a94) / denom).powf(a96)
        }
    } else {
        (a90 + a91 * mass.powf(3.5)) / (a92 * mass.powi(3) + mass.powf(a93)) - 1.0
    }
}

// ── MS evolution interpolation ────────────────────────────────────────────

/// SSE `taumin`: below this τ the β/γ terms are dropped to avoid underflow.
const MS_TAU_MIN: f64 = 5e-8;

/// Hook mass M_hook (SSE `zpars(1)`): stars above it have a MS hook.
#[must_use]
#[inline]
fn mhook(ze: f64) -> f64 {
    1.0185 + ze * (0.16015 + ze * 0.0892)
}

/// Hook interpolation factors (τ₁, τ₂) at fractional MS age τ (SSE `hrdiag`).
///
/// With t_hook = μ·t_BGB and t = τ·t_MS:
/// τ₁ = min(1, t/t_hook), τ₂ = clamp((t − 0.99·t_hook) / (0.01·t_hook), 0, 1).
///
/// `mu` is the hook fraction μ and `f_ms` = max(x, μ), so t/t_hook = τ·f_ms/μ.
#[must_use]
#[inline]
fn hook_taus(tau: f64, mu: f64, f_ms: f64) -> (f64, f64) {
    let t_over_thook = tau * f_ms / mu;
    let tau1 = t_over_thook.min(1.0);
    let tau2 = ((t_over_thook - 0.99) / 0.01).clamp(0.0, 1.0);
    (tau1, tau2)
}

/// Inputs shared by the MS luminosity and radius fits at one (M, Z, τ).
struct MsPoint {
    /// Metallicity clamped to the fit range.
    z: f64,
    /// ζ = log₁₀(Z / 0.02).
    ze: f64,
    /// Fractional MS age, clamped to \[0, 1\].
    tau: f64,
    /// Hook interpolation factor τ₁.
    tau1: f64,
    /// Hook interpolation factor τ₂.
    tau2: f64,
}

impl MsPoint {
    /// Build the shared inputs from mass, metallicity and fractional MS age.
    fn new(mass: f64, z: f64, tau: f64) -> Self {
        let z = z.clamp(0.0001, 0.03);
        let ze = zeta(z);
        let mu = thook_fraction(mass, ze);
        Self::with_fractions(z, ze, tau, mu, mu.max(tms_floor_fraction(z)))
    }

    /// Build from already-computed ζ, μ and max(x, μ) (avoids recomputing them).
    fn with_fractions(z: f64, ze: f64, tau: f64, mu: f64, f_ms: f64) -> Self {
        let tau = tau.clamp(0.0, 1.0);
        let (tau1, tau2) = hook_taus(tau, mu, f_ms);
        Self {
            z,
            ze,
            tau,
            tau1,
            tau2,
        }
    }
}

/// Main-sequence luminosity at fractional age τ = t/t_MS.
///
/// HPT00 Eq. 12 as implemented in SSE `hrdiag`:
/// L(τ) = L_ZAMS × 10^(α·τ + β·τ^η + (ℓ − α − β)·τ² − δ·(τ₁² − τ₂²))
///
/// where ℓ = log₁₀(L_TMS / L_ZAMS) and τ₁, τ₂ place the hook at the end of
/// the MS (only stars above M_hook ≈ 1.02 M☉ at Z = 0.02 have δ > 0).
///
/// `tau` is clamped to \[0, 1\]. Returns luminosity in L☉.
#[must_use]
pub fn ms_luminosity(mass: f64, z: f64, tau: f64) -> f64 {
    ms_luminosity_at(mass, &MsPoint::new(mass, z, tau))
}

/// [`ms_luminosity`] on precomputed shared inputs.
#[must_use]
fn ms_luminosity_at(mass: f64, p: &MsPoint) -> f64 {
    let l_zams = zams_luminosity(mass, p.z);
    let l_tms = tms_luminosity(mass, p.z);
    if l_zams <= 0.0 || l_tms <= 0.0 {
        return 0.0;
    }
    let (ze, tau) = (p.ze, p.tau);
    let ell = (l_tms / l_zams).log10();
    let alpha = lalpha(mass, ze, p.z);
    let beta = lbeta(mass, ze);
    let eta = leta(mass, ze);
    let dell = lhook(mass, ze);
    let dtau = p.tau1 * p.tau1 - p.tau2 * p.tau2;

    let xx = if tau > MS_TAU_MIN {
        alpha * tau + beta * tau.powf(eta) + (ell - alpha - beta) * tau * tau - dell * dtau
    } else {
        alpha * tau + (ell - alpha) * tau * tau - dell * dtau
    };

    l_zams * 10.0_f64.powf(xx)
}

/// Main-sequence radius at fractional age τ = t/t_MS.
///
/// HPT00 Eq. 13 as implemented in SSE `hrdiag`:
/// R(τ) = R_ZAMS × 10^(α·τ + β·τ^10 + γ·τ^40 + (ρ − α − β − γ)·τ³ − δ·(τ₁³ − τ₂³))
///
/// For M < M_hook − 0.3 the radius is floored at the degenerate-star value
/// 0.0258 (1 + X)^(5/3) M^(−1/3) with X = 0.76 − 3Z (SSE `hrdiag`).
///
/// `tau` is clamped to \[0, 1\]. Returns radius in R☉.
#[must_use]
pub fn ms_radius(mass: f64, z: f64, tau: f64) -> f64 {
    ms_radius_at(mass, &MsPoint::new(mass, z, tau))
}

/// [`ms_radius`] on precomputed shared inputs.
#[must_use]
fn ms_radius_at(mass: f64, p: &MsPoint) -> f64 {
    let r_zams = zams_radius(mass, p.z);
    let r_tms = tms_radius(mass, p.z);
    if r_zams <= 0.0 || r_tms <= 0.0 {
        return 0.0;
    }
    let (ze, tau) = (p.ze, p.tau);
    let rho = (r_tms / r_zams).log10();
    let alpha = ralpha(mass, ze);
    let beta = rbeta(mass, ze, p.z);
    let gamma = rgamma(mass, ze);
    let delr = rhook(mass, ze);
    let dtau = p.tau1.powi(3) - p.tau2.powi(3);

    let xx = if tau > MS_TAU_MIN {
        alpha * tau
            + beta * tau.powi(10)
            + gamma * tau.powi(40)
            + (rho - alpha - beta - gamma) * tau.powi(3)
            - delr * dtau
    } else {
        alpha * tau + (rho - alpha) * tau.powi(3) - delr * dtau
    };
    let r = r_zams * 10.0_f64.powf(xx);

    if mass < mhook(ze) - 0.3 {
        let hydrogen = 0.76 - 3.0 * p.z;
        let r_degenerate = 0.0258 * (1.0 + hydrogen).powf(5.0 / 3.0) * mass.powf(-1.0 / 3.0);
        r.max(r_degenerate)
    } else {
        r
    }
}

/// Main-sequence effective temperature at fractional age τ.
///
/// Derived from [`ms_luminosity`] and [`ms_radius`] via Stefan-Boltzmann.
#[must_use]
pub fn ms_temperature(mass: f64, z: f64, tau: f64) -> f64 {
    let l = ms_luminosity(mass, z, tau);
    let r = ms_radius(mass, z, tau);
    if l <= 0.0 || r <= 0.0 {
        return 0.0;
    }
    crate::constants::T_SUN * l.powf(0.25) / r.sqrt()
}

/// Main-sequence properties at a given age (years).
///
/// Computes τ = age / t_MS, then returns (L, R, T) at that point.
/// If age > t_MS, clamps to τ = 1.0 (TMS values).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
pub struct MsProperties {
    /// Fractional MS age (0 = ZAMS, 1 = TMS).
    pub tau: f64,
    /// Luminosity in solar luminosities.
    pub luminosity_solar: f64,
    /// Radius in solar radii.
    pub radius_solar: f64,
    /// Effective temperature in Kelvin.
    pub temperature_k: f64,
}

/// Compute MS properties at a given age (years) for mass and metallicity.
#[must_use]
pub fn ms_properties(mass: f64, z: f64, age_years: f64) -> MsProperties {
    let z = z.clamp(0.0001, 0.03);
    let ze = zeta(z);
    let mu = thook_fraction(mass, ze);
    let f_ms = mu.max(tms_floor_fraction(z));
    let t_bgb_myr = t_bgb(mass, z);
    let t_ms = if t_bgb_myr > 0.0 {
        f_ms * t_bgb_myr * 1e6
    } else {
        0.0
    };
    let tau = if t_ms > 0.0 { age_years / t_ms } else { 0.0 };
    ms_properties_at(mass, &MsPoint::with_fractions(z, ze, tau, mu, f_ms))
}

/// [`ms_properties`] on precomputed shared inputs.
#[must_use]
fn ms_properties_at(mass: f64, p: &MsPoint) -> MsProperties {
    let luminosity_solar = ms_luminosity_at(mass, p);
    let radius_solar = ms_radius_at(mass, p);
    let temperature_k = if luminosity_solar > 0.0 && radius_solar > 0.0 {
        crate::constants::T_SUN * luminosity_solar.powf(0.25) / radius_solar.sqrt()
    } else {
        0.0
    };
    MsProperties {
        tau: p.tau,
        luminosity_solar,
        radius_solar,
        temperature_k,
    }
}

// ── Post-MS: giant branch coefficients (from xg data) ────────────────────

// L_BGB coefficients: gbp(1)–gbp(8) from xg(1..24)
const XG1: [f64; 4] = xg_slice(1);
const XG5: [f64; 4] = xg_slice(5);
const XG9: [f64; 4] = xg_slice(9);
const XG13: [f64; 4] = xg_slice(13);
const XG17: [f64; 3] = xg_slice(17);
const XG20: [f64; 3] = xg_slice(20);
const XG23: f64 = tables::XG[22];
const XG24: f64 = tables::XG[23];

// R_GB coefficients: gbp(17)–gbp(23) from xg(45..66)
const XG45: [f64; 6] = xg_slice(45);
const XG51: [f64; 5] = xg_slice(51);
/// xg(56..61) → gbp(22), a degree-5 polynomial in ζ.
const XG56: [f64; 6] = xg_slice(56);
/// xg(62..66) → gbp(23), a degree-4 polynomial in ζ.
const XG62: [f64; 5] = xg_slice(62);

/// `N` consecutive `xg` coefficients starting at Fortran index `first`.
const fn xg_slice<const N: usize>(first: usize) -> [f64; N] {
    let mut out = [0.0; N];
    let mut i = 0;
    while i < N {
        out[i] = tables::XG[first - 1 + i];
        i += 1;
    }
    out
}

/// 4-term polynomial evaluation for gb coefficients.
#[must_use]
#[inline]
fn coeff4(c: &[f64; 4], ze: f64) -> f64 {
    c[0] + ze * (c[1] + ze * (c[2] + ze * c[3]))
}

/// 3-term polynomial evaluation.
#[must_use]
#[inline]
fn coeff3(c: &[f64; 3], ze: f64) -> f64 {
    c[0] + ze * (c[1] + ze * c[2])
}

/// Luminosity at the base of the giant branch L_BGB (L☉).
///
/// HPT00 Eq. 7. This is the luminosity when the star leaves the
/// Hertzsprung gap and begins ascending the RGB.
#[must_use]
pub fn lbgb(mass: f64, z: f64) -> f64 {
    if mass <= 0.0 {
        return 0.0;
    }
    let ze = zeta(z.clamp(0.0001, 0.03));

    let g1 = coeff4(&XG1, ze);
    let g5 = coeff4(&XG5, ze);
    let g9 = coeff4(&XG9, ze);
    let g13 = coeff4(&XG13, ze);
    let g17 = coeff3(&XG17, ze);
    let g20 = coeff3(&XG20, ze);
    // gbp(3) = g9^g20, gbp(7) = g23, gbp(8) = g24
    let g3 = g9.powf(g20);

    // SSE lbgbf: (a1·M^a5 + a2·M^a8) / (a3 + a4·M^a7 + M^a6), where
    // a1 = g1, a2 = g5, a3 = g9^g20, a4 = g13, a5 = g17, a6 = g20, a7 = XG23, a8 = XG24.
    let num = g1 * mass.powf(g17) + g5 * mass.powf(XG24);
    let den = g3 + g13 * mass.powf(XG23) + mass.powf(g20);

    if den <= 0.0 { 0.0 } else { num / den }
}

/// Radius on the red giant branch R_GB (R☉).
///
/// HPT00. Given luminosity (L☉) and mass (M☉), computes the RGB radius
/// using the giant branch radius relation.
#[must_use]
pub fn rgb_radius(mass: f64, luminosity_solar: f64, z: f64) -> f64 {
    if mass <= 0.0 || luminosity_solar <= 0.0 {
        return 0.0;
    }
    let z = z.clamp(0.0001, 0.03);
    let ze = zeta(z);

    // gbp(17): computed via log10 relation in zcnsts.f, not a simple polynomial.
    // Use the xg-based coefficients for gbp(20)–gbp(23).
    let a17 = {
        let lz = ze + Z_SUN.log10();
        let v = 10.0_f64.powf(-4.6739 - 0.9394 * lz);
        v.max(-0.04167 + 55.67 * z)
            .min(0.4771 - 9329.21 * z.powf(2.94))
    };
    let a18 = (0.397 + ze * (0.28826 + 0.5293 * ze)).min(0.54);
    let a19 = {
        let lz = ze + Z_SUN.log10();
        let v = 10.0_f64.powf((-2.2794 - lz * (1.5175 + 0.254 * lz)).max(-0.1451));
        if z > 0.004 {
            v.max(0.7307 + 14265.1 * z.powf(3.395))
        } else {
            v
        }
    };

    // gbp(20)–gbp(23): rational function coefficients for A1 in rgbf
    let g20 =
        XG45[0] + ze * (XG45[1] + ze * (XG45[2] + ze * (XG45[3] + ze * (XG45[4] + ze * XG45[5]))));
    let g21 = coeff(&XG51, ze);
    let g22 =
        XG56[0] + ze * (XG56[1] + ze * (XG56[2] + ze * (XG56[3] + ze * (XG56[4] + ze * XG56[5]))));
    let g23 = coeff(&XG62, ze);

    let a1_rgb = (g20 / mass.powf(g21)).min(g22 / mass.powf(g23));

    a1_rgb * (luminosity_solar.powf(a18) + a17 * luminosity_solar.powf(a19))
}

// ── Post-MS: Hertzsprung Gap and RGB evolution ───────────────────────────

/// Core mass at the terminal main sequence as a fraction of the core mass at
/// the base of the giant branch: Mc_TMS / Mc_BGB (SSE `mctmsf`).
///
/// HPT00: η = (1.586 + M^5.25) / (2.434 + 1.02 M^5.25). Multiply by Mc_BGB to
/// get the core mass at the start of the Hertzsprung gap. This is **not** a
/// fraction of the total stellar mass.
#[must_use]
pub fn mc_fraction_tms(mass: f64) -> f64 {
    if mass <= 0.0 {
        return 0.0;
    }
    giant::mctmsf(mass)
}

/// Hertzsprung Gap (subgiant) luminosity at fractional HG age.
///
/// SSE `hrdiag`: L = L_TMS × (L_EHG / L_TMS)^τ_HG, where τ_HG = (t − t_MS) /
/// (t_BGB − t_MS) and L_EHG is L_BGB, or the He-ignition luminosity for
/// M > M_FGB (stars that ignite helium in the gap). `tau_hg` is clamped to
/// \[0, 1\]. Returns 0 for non-positive mass.
#[must_use]
pub fn hg_luminosity(mass: f64, z: f64, tau_hg: f64) -> f64 {
    if mass.is_nan() || mass <= 0.0 {
        return 0.0;
    }
    let tau = tau_hg.clamp(0.0, 1.0);
    let c = giant::GbCoeffs::new(z);
    let t = track::star(&c, 1, mass, mass);
    t.lums[2] * (t.lums[3] / t.lums[2]).powf(tau)
}

/// Hertzsprung Gap (subgiant) radius at fractional HG age.
///
/// SSE `hrdiag`: R = R_TMS × (R_EHG / R_TMS)^τ_HG, where R_EHG is the
/// giant-branch radius at L_BGB for M ≤ M_FGB and, above M_FGB, the minimum
/// core-helium-burning radius blended towards the GB radius (blue-loop
/// stars). `tau_hg` is clamped to \[0, 1\]. This is the bare fit, without
/// the small-envelope perturbation [`evolve`] applies.
#[must_use]
pub fn hg_radius(mass: f64, z: f64, tau_hg: f64) -> f64 {
    if mass.is_nan() || mass <= 0.0 {
        return 0.0;
    }
    let tau = tau_hg.clamp(0.0, 1.0);
    let c = giant::GbCoeffs::new(z);
    let t = track::star(&c, 1, mass, mass);
    let rtms = tms_radius(mass, c.z);
    let rg = c.rgbf(mass, t.lums[3]);
    let zp = &c.zp;
    let rx = if mass <= zp[3] {
        rg
    } else {
        let rmin = c.rminf(mass);
        let ry = c.ragbf(mass, t.lums[4], zp[2]);
        let mut rx = rmin.min(ry);
        if mass <= 12.0 {
            let texp = (mass / 12.0).ln() / (zp[3] / 12.0).ln();
            rx = rmin * (rg / rmin).powf(texp);
        }
        if c.tblf(mass, zp[2], zp[3]) < 1.0e-14 {
            rx = ry;
        }
        rx
    };
    rtms * (rx / rtms).powf(tau)
}

/// Red giant branch luminosity at fractional GB age (L☉).
///
/// SSE `lgbtf`: the luminosity of the H-shell-burning giant follows the
/// core mass–luminosity relation as the core grows,
/// L(t) = D·((p − 1)·A·D·(t∞ − t))^(p/(1−p)) (and the B, q branch above M_x).
/// `tau_rgb` is the fractional age from the BGB (0) to helium ignition (1),
/// clamped to \[0, 1\]. Stars above M_FGB have no giant branch; for them this
/// returns the He-ignition luminosity.
#[must_use]
pub fn rgb_luminosity(mass: f64, z: f64, tau_rgb: f64) -> f64 {
    if mass.is_nan() || mass <= 0.0 {
        return 0.0;
    }
    let tau = tau_rgb.clamp(0.0, 1.0);
    let c = giant::GbCoeffs::new(z);
    let t = track::star(&c, 1, mass, mass);
    let ts = &t.tscls;
    if ts[2] <= ts[1] || mass < 0.1 {
        return t.lums[4];
    }
    let age = ts[1] + tau * (ts[2] - ts[1]);
    giant::lgbtf(age, t.gb[1], &t.gb, ts[4], ts[5], ts[6])
}

/// Coarse evolutionary phase from SSE fitting formulae.
///
/// [`StellarType`] gives Hurley's full 16-type classification.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[non_exhaustive]
pub enum SsePhase {
    /// Main sequence (core hydrogen burning).
    MainSequence,
    /// Hertzsprung Gap (subgiant, shell hydrogen burning).
    HertzsprungGap,
    /// Red Giant Branch (deep convective envelope, degenerate He core).
    RedGiantBranch,
    /// Core Helium Burning (horizontal branch, red clump or blue loop).
    CoreHeliumBurning,
    /// White dwarf remnant.
    WhiteDwarf,
    /// Neutron star remnant.
    NeutronStar,
    /// Black hole remnant.
    BlackHole,
    /// Asymptotic giant branch (early AGB or thermally pulsing AGB).
    AsymptoticGiantBranch,
    /// Naked helium star (helium main sequence, gap or giant branch).
    NakedHelium,
    /// No remnant: the star was disrupted (e.g. carbon deflagration).
    MasslessRemnant,
}

/// Hurley, Pols & Tout (2000) stellar type, the SSE/BSE `kw` index 0–15.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub enum StellarType {
    /// 0: deeply or fully convective low-mass MS star (M < M_hook − 0.3).
    LowMassMainSequence,
    /// 1: main-sequence star.
    #[default]
    MainSequence,
    /// 2: Hertzsprung gap.
    HertzsprungGap,
    /// 3: first giant branch.
    FirstGiantBranch,
    /// 4: core helium burning.
    CoreHeliumBurning,
    /// 5: early asymptotic giant branch.
    EarlyAgb,
    /// 6: thermally pulsing asymptotic giant branch.
    ThermallyPulsingAgb,
    /// 7: naked helium star main sequence.
    NakedHeliumMainSequence,
    /// 8: naked helium star Hertzsprung gap.
    NakedHeliumHertzsprungGap,
    /// 9: naked helium star giant branch.
    NakedHeliumGiantBranch,
    /// 10: helium white dwarf.
    HeliumWhiteDwarf,
    /// 11: carbon/oxygen white dwarf.
    CarbonOxygenWhiteDwarf,
    /// 12: oxygen/neon white dwarf.
    OxygenNeonWhiteDwarf,
    /// 13: neutron star.
    NeutronStar,
    /// 14: black hole.
    BlackHole,
    /// 15: massless remnant.
    MasslessRemnant,
}

impl StellarType {
    /// All types in `kw` order.
    const ALL: [Self; 16] = [
        Self::LowMassMainSequence,
        Self::MainSequence,
        Self::HertzsprungGap,
        Self::FirstGiantBranch,
        Self::CoreHeliumBurning,
        Self::EarlyAgb,
        Self::ThermallyPulsingAgb,
        Self::NakedHeliumMainSequence,
        Self::NakedHeliumHertzsprungGap,
        Self::NakedHeliumGiantBranch,
        Self::HeliumWhiteDwarf,
        Self::CarbonOxygenWhiteDwarf,
        Self::OxygenNeonWhiteDwarf,
        Self::NeutronStar,
        Self::BlackHole,
        Self::MasslessRemnant,
    ];

    /// The SSE/BSE `kw` index (0–15).
    #[must_use]
    pub fn kw(self) -> u8 {
        // Discriminants follow declaration order, which is `kw` order.
        self as u8
    }

    /// The type for an SSE/BSE `kw` index, or `None` outside 0–15.
    #[must_use]
    pub fn from_kw(kw: u8) -> Option<Self> {
        Self::ALL.get(usize::from(kw)).copied()
    }

    /// The coarse [`SsePhase`] this type belongs to.
    #[must_use]
    pub fn phase(self) -> SsePhase {
        match self {
            Self::LowMassMainSequence | Self::MainSequence => SsePhase::MainSequence,
            Self::HertzsprungGap => SsePhase::HertzsprungGap,
            Self::FirstGiantBranch => SsePhase::RedGiantBranch,
            Self::CoreHeliumBurning => SsePhase::CoreHeliumBurning,
            Self::EarlyAgb | Self::ThermallyPulsingAgb => SsePhase::AsymptoticGiantBranch,
            Self::NakedHeliumMainSequence
            | Self::NakedHeliumHertzsprungGap
            | Self::NakedHeliumGiantBranch => SsePhase::NakedHelium,
            Self::HeliumWhiteDwarf | Self::CarbonOxygenWhiteDwarf | Self::OxygenNeonWhiteDwarf => {
                SsePhase::WhiteDwarf
            }
            Self::NeutronStar => SsePhase::NeutronStar,
            Self::BlackHole => SsePhase::BlackHole,
            Self::MasslessRemnant => SsePhase::MasslessRemnant,
        }
    }
}

/// White-dwarf cooling law (SSE `wdflag`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub enum WhiteDwarfCooling {
    /// Mestel (1952) cooling, L ∝ M Z^0.4 / (A (t + 0.1))^1.4 (`wdflag` = 0).
    Mestel,
    /// Modified Mestel cooling with a steeper decline after 9 Gyr (`wdflag` = 1;
    /// the SSE default).
    #[default]
    ModifiedMestel,
}

/// Neutron-star / black-hole mass prescription (SSE `nsflag`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub enum NsBhMass {
    /// Hurley et al. (2000): M_rem = 1.17 + 0.09 M_c (`nsflag` = 0).
    Hurley2000,
    /// Belczynski et al. (2002, ApJ 572, 407), with fallback for
    /// 5 < M_c < 7.6 M☉ and direct collapse above (`nsflag` = 1; the SSE default).
    #[default]
    Belczynski2002,
}

/// White-dwarf mass at the end of the AGB (SSE `ifflag`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[non_exhaustive]
pub enum WhiteDwarfMass {
    /// The core mass when the AGB ends (`ifflag` = 0; the SSE default).
    #[default]
    CoreMass,
    /// Initial–final mass relation of Han, Podsiadlowski & Eggleton
    /// (1995, MNRAS 272, 800) (`ifflag` = 1).
    Hpe1995,
}

/// Wind, remnant and cooling options for [`evolve_with`].
///
/// Defaults match Hurley's distributed `evolve.in`: Reimers η = 0.5,
/// helium-star wind factor 0.5, modified-Mestel cooling, Belczynski (2002)
/// remnant masses, white-dwarf mass = core mass, maximum NS mass 3 M☉.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
pub struct SseOptions {
    /// Reimers mass-loss coefficient η (SSE `neta`). Zero switches off all
    /// winds, as in SSE, and selects the analytic constant-mass evaluation.
    #[serde(default = "default_reimers_eta")]
    pub reimers_eta: f64,
    /// Helium-star wind factor (SSE `hewind`), scaling 10⁻¹³ L^1.5 M☉/yr.
    #[serde(default = "default_helium_wind")]
    pub helium_wind: f64,
    /// White-dwarf cooling law.
    pub white_dwarf_cooling: WhiteDwarfCooling,
    /// Neutron-star / black-hole mass prescription.
    pub ns_bh_mass: NsBhMass,
    /// White-dwarf mass at the end of the AGB.
    pub white_dwarf_mass: WhiteDwarfMass,
    /// Maximum neutron-star mass (M☉); heavier compact remnants are black holes.
    pub max_neutron_star_mass: f64,
}

/// Serde default for [`SseOptions::reimers_eta`].
fn default_reimers_eta() -> f64 {
    0.5
}

/// Serde default for [`SseOptions::helium_wind`].
fn default_helium_wind() -> f64 {
    0.5
}

impl SseOptions {
    /// The default options with winds switched off (constant mass).
    #[must_use]
    pub fn without_winds() -> Self {
        Self {
            reimers_eta: 0.0,
            ..Self::default()
        }
    }

    /// Whether stellar winds are on (η > 10⁻¹⁴, SSE's own threshold).
    #[must_use]
    pub fn has_winds(&self) -> bool {
        self.reimers_eta > 1.0e-14
    }
}

impl Default for SseOptions {
    fn default() -> Self {
        Self {
            reimers_eta: default_reimers_eta(),
            helium_wind: default_helium_wind(),
            white_dwarf_cooling: WhiteDwarfCooling::default(),
            ns_bh_mass: NsBhMass::default(),
            white_dwarf_mass: WhiteDwarfMass::default(),
            max_neutron_star_mass: 3.0,
        }
    }
}

/// Full stellar properties at any evolutionary stage.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
pub struct StellarState {
    /// Evolutionary phase.
    pub phase: SsePhase,
    /// Luminosity in solar luminosities.
    pub luminosity_solar: f64,
    /// Radius in solar radii.
    pub radius_solar: f64,
    /// Effective temperature in Kelvin.
    pub temperature_k: f64,
    /// Core mass fraction (Mc/M), with M the current mass.
    pub core_mass_fraction: f64,
    /// Hurley stellar type (`kw` 0–15).
    #[serde(default)]
    pub stellar_type: StellarType,
    /// Current mass (M☉). Equal to the initial mass until a remnant forms.
    #[serde(default)]
    pub mass_solar: f64,
    /// Core mass (M☉): the helium core, or the CO core on the TP-AGB and for
    /// naked helium giants; the whole mass for compact remnants.
    #[serde(default)]
    pub core_mass_solar: f64,
}

/// Timescales, luminosities and core masses that define an SSE track.
///
/// Times are ages in Myr from the ZAMS; luminosities are in L☉, masses in M☉.
/// They describe the star at its initial mass (no winds). With winds the
/// main sequence is unchanged, but later phases shift as the star loses mass
/// and `remnant_formation_myr` is only indicative.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[non_exhaustive]
pub struct SseTimescales {
    /// End of the main sequence, t_MS.
    pub main_sequence_myr: f64,
    /// Base of the giant branch (He ignition for M > M_FGB), t_BGB.
    pub base_giant_branch_myr: f64,
    /// Helium ignition, t_HeI.
    pub helium_ignition_myr: f64,
    /// Base of the AGB (end of core helium burning), t_BAGB.
    pub base_agb_myr: f64,
    /// First thermal pulse on the AGB, t_TP.
    pub thermal_pulse_myr: f64,
    /// Remnant formation at constant mass (end of the AGB, or of the
    /// naked-helium phase when the core first reaches the total mass);
    /// with winds the remnant forms earlier.
    pub remnant_formation_myr: f64,
    /// ZAMS luminosity.
    pub zams_luminosity: f64,
    /// Luminosity at the end of the MS.
    pub tms_luminosity: f64,
    /// Luminosity at the end of the HG (L_BGB, or L_HeI for M > M_FGB).
    pub end_hg_luminosity: f64,
    /// Helium-ignition luminosity, L_HeI.
    pub helium_ignition_luminosity: f64,
    /// Luminosity at the base of the AGB.
    pub base_agb_luminosity: f64,
    /// Core mass at the base of the giant branch.
    pub base_giant_branch_core_mass: f64,
    /// Core mass at the base of the AGB.
    pub base_agb_core_mass: f64,
}

/// Mass, metallicity and age validation shared by the `evolve*` functions.
fn valid_evolve_input(mass: f64, z: f64, age_years: f64) -> bool {
    mass.is_finite() && mass > 0.0 && !age_years.is_nan() && age_years >= 0.0 && !z.is_nan()
}

/// Zeroed main-sequence state returned for invalid input.
fn invalid_state() -> StellarState {
    StellarState {
        phase: SsePhase::MainSequence,
        luminosity_solar: 0.0,
        radius_solar: 0.0,
        temperature_k: 0.0,
        core_mass_fraction: 0.0,
        stellar_type: StellarType::MainSequence,
        mass_solar: 0.0,
        core_mass_solar: 0.0,
    }
}

/// Convert an evaluator state into the public type.
fn to_stellar_state(s: hrdiag::HrState) -> StellarState {
    let stellar_type = StellarType::from_kw(s.kw).unwrap_or(StellarType::MasslessRemnant);
    // SSE gives black holes and massless remnants placeholder L and R
    // (1e-10 L☉), so no temperature is derived for them.
    let has_photosphere = !matches!(
        stellar_type,
        StellarType::BlackHole | StellarType::MasslessRemnant
    );
    let temperature_k = if has_photosphere && s.lum > 0.0 && s.r > 0.0 {
        crate::constants::T_SUN * s.lum.powf(0.25) / s.r.sqrt()
    } else {
        0.0
    };
    StellarState {
        phase: stellar_type.phase(),
        luminosity_solar: s.lum,
        radius_solar: s.r,
        temperature_k,
        core_mass_fraction: if s.mt > 0.0 && stellar_type != StellarType::MasslessRemnant {
            (s.mc / s.mt).clamp(0.0, 1.0)
        } else {
            0.0
        },
        stellar_type,
        mass_solar: s.mt,
        // SSE leaves Mc,max in `mc` for a massless remnant; there is no core.
        core_mass_solar: if stellar_type == StellarType::MasslessRemnant {
            0.0
        } else {
            s.mc
        },
    }
}

/// Evolve a star to the given age using the SSE fitting formulae.
///
/// Returns the stellar state at `age_years` for a star of initial `mass`
/// (M☉) and metallicity `z`, with the default [`SseOptions`]. See
/// [`evolve_with`] for the model and its assumptions.
#[must_use]
pub fn evolve(mass: f64, z: f64, age_years: f64) -> StellarState {
    evolve_with(mass, z, age_years, &SseOptions::default())
}

/// Evolve a star to the given age with explicit wind, remnant and cooling options.
///
/// A port of Hurley, Pols & Tout (2000) SSE (`star.f`, `hrdiag.f`,
/// `mlwind.f`, `deltat.f`, `evolv1.f`) covering every stellar type: MS, HG,
/// giant branch, core helium burning, early and thermally pulsing AGB, naked
/// helium stars, white dwarfs, neutron stars, black holes and massless
/// remnants.
///
/// **With winds** (the default, η > 0) the star is integrated from the ZAMS
/// with SSE's own time-step control and mass-loss rates: Reimers on the
/// giant branches, Vassiliadis & Wood on the AGB, Nieuwenhuijzen & de Jager
/// above 4000 L☉, Wolf-Rayet-like and helium-star winds, and LBV mass loss.
/// Main-sequence stars that lose mass are rejuvenated as in SSE. The cost
/// grows with age (hundreds of steps to a white dwarf, ~0.1–1 ms); use
/// [`SseModel::evolve_track`] to sample many ages from one integration.
///
/// **Without winds** ([`SseOptions::without_winds`], η = 0) the star keeps
/// its initial mass until it becomes a remnant, and the age is mapped
/// directly onto the SSE phases (no time-stepping), with the events that
/// change the path located analytically. At constant mass AGB cores grow to
/// min(M, M_c,max), so stars above ~1.44 M☉ end in a supernova (a massless
/// remnant when the BAGB core is below 1.6 M☉) and AGB white dwarfs carry
/// the full core mass; [`WhiteDwarfMass::Hpe1995`] gives empirical masses.
///
/// Like COSMIC, masses above 100 M☉ are not capped. Below 0.1 M☉ SSE has no
/// post-MS model and the TMS state is held after t_MS.
///
/// `mass` must be finite and positive, `age_years` non-negative, and `z`
/// not NaN (it is clamped to \[0.0001, 0.03\]). Other inputs are logged at
/// `warn` level and return an all-zero main-sequence state.
#[must_use]
pub fn evolve_with(mass: f64, z: f64, age_years: f64, options: &SseOptions) -> StellarState {
    if z.is_nan() {
        tracing::warn!(mass, z, age_years, "non-physical input to sse::evolve");
        return invalid_state();
    }
    SseModel::new(z).evolve_with(mass, age_years, options)
}

/// Evolve a naked helium star from its helium ZAMS, with default options.
///
/// See [`evolve_helium_star_with`].
#[must_use]
pub fn evolve_helium_star(mass: f64, z: f64, age_years: f64) -> StellarState {
    evolve_helium_star_with(mass, z, age_years, &SseOptions::default())
}

/// Evolve a naked helium star of `mass` (M☉) from its helium ZAMS to `age_years`.
///
/// SSE types 7–9 (helium MS, gap, giant branch) and the white dwarf, neutron
/// star or black hole that follows, at constant mass. Helium stars lighter
/// than the core mass at helium ignition of an M_HeF star become helium
/// white dwarfs immediately, as in SSE. Input handling is as for
/// [`evolve_with`].
#[must_use]
pub fn evolve_helium_star_with(
    mass: f64,
    z: f64,
    age_years: f64,
    options: &SseOptions,
) -> StellarState {
    if z.is_nan() {
        tracing::warn!(
            mass,
            z,
            age_years,
            "non-physical input to sse::evolve_helium_star"
        );
        return invalid_state();
    }
    SseModel::new(z).evolve_helium_star_with(mass, age_years, options)
}

/// Characteristic timescales, luminosities and core masses of an SSE track.
///
/// Returns `None` for non-finite or non-positive mass, NaN `z`, or
/// M < 0.1 M☉ (no post-MS model).
#[must_use]
pub fn timescales(mass: f64, z: f64) -> Option<SseTimescales> {
    if z.is_nan() {
        return None;
    }
    SseModel::new(z).timescales(mass)
}

/// SSE evolution model for one metallicity.
///
/// Building a model evaluates the ~80 metallicity-dependent giant-branch
/// coefficients once (SSE `zcnsts`); reuse it to evolve many stars of the
/// same Z. The free functions [`evolve`], [`evolve_helium_star`] and
/// [`timescales`] build a model per call.
#[derive(Debug, Clone)]
pub struct SseModel {
    coeffs: giant::GbCoeffs,
}

impl SseModel {
    /// Build the model for metallicity `z`, clamped to \[0.0001, 0.03\].
    ///
    /// A NaN `z` is treated as solar (Z = 0.02) and logged at `warn` level.
    #[must_use]
    pub fn new(z: f64) -> Self {
        let z = if z.is_nan() {
            tracing::warn!("NaN metallicity in SseModel::new — using Z = 0.02");
            Z_SUN
        } else {
            z
        };
        Self {
            coeffs: giant::GbCoeffs::new(z),
        }
    }

    /// The metallicity used by the model (after clamping).
    #[must_use]
    pub fn metallicity(&self) -> f64 {
        self.coeffs.z
    }

    /// Evolve a star of initial `mass` (M☉) to `age_years` with default options.
    #[must_use]
    pub fn evolve(&self, mass: f64, age_years: f64) -> StellarState {
        self.evolve_with(mass, age_years, &SseOptions::default())
    }

    /// Evolve a star of initial `mass` (M☉) to `age_years`; see [`evolve_with`].
    #[must_use]
    pub fn evolve_with(&self, mass: f64, age_years: f64, options: &SseOptions) -> StellarState {
        if !valid_evolve_input(mass, self.coeffs.z, age_years) {
            tracing::warn!(mass, age_years, "non-physical input to sse::evolve");
            return invalid_state();
        }
        let age_myr = age_years / 1e6;
        // Below 0.1 M☉ SSE has no post-MS model and no MS winds: use the
        // analytic path, which holds the TMS state.
        if options.has_winds() && mass >= 0.1 {
            let states = evolv::evolve(&self.coeffs, 1, mass, &[age_myr], options);
            states
                .first()
                .map_or_else(invalid_state, |s| to_stellar_state(*s))
        } else {
            to_stellar_state(hrdiag::evolve(&self.coeffs, mass, age_myr, options))
        }
    }

    /// Evolve a star once and report its state at each age in `ages_years`.
    ///
    /// With winds this integrates a single SSE run and samples it, which is
    /// far cheaper than one [`evolve_with`](Self::evolve_with) call per age;
    /// each sample can differ from a separate call by the time-step
    /// tolerance, because SSE ends a step at every requested age. Without
    /// winds each age is evaluated exactly. Ages must be non-negative and in
    /// ascending order; otherwise every entry is the zeroed state returned
    /// for invalid input.
    #[must_use]
    pub fn evolve_track(
        &self,
        mass: f64,
        ages_years: &[f64],
        options: &SseOptions,
    ) -> Vec<StellarState> {
        let ordered = ages_years.windows(2).all(|w| w[0] <= w[1]);
        let valid = ordered
            && ages_years
                .iter()
                .all(|&a| valid_evolve_input(mass, self.coeffs.z, a));
        if !valid {
            tracing::warn!(mass, "invalid mass or unsorted ages in sse::evolve_track");
            return vec![invalid_state(); ages_years.len()];
        }
        if options.has_winds() && mass >= 0.1 {
            let ages_myr: Vec<f64> = ages_years.iter().map(|a| a / 1e6).collect();
            evolv::evolve(&self.coeffs, 1, mass, &ages_myr, options)
                .into_iter()
                .map(to_stellar_state)
                .collect()
        } else {
            ages_years
                .iter()
                .map(|&a| to_stellar_state(hrdiag::evolve(&self.coeffs, mass, a / 1e6, options)))
                .collect()
        }
    }

    /// Evolve a naked helium star from its helium ZAMS with default options.
    #[must_use]
    pub fn evolve_helium_star(&self, mass: f64, age_years: f64) -> StellarState {
        self.evolve_helium_star_with(mass, age_years, &SseOptions::default())
    }

    /// Evolve a naked helium star; see [`evolve_helium_star_with`].
    #[must_use]
    pub fn evolve_helium_star_with(
        &self,
        mass: f64,
        age_years: f64,
        options: &SseOptions,
    ) -> StellarState {
        if !valid_evolve_input(mass, self.coeffs.z, age_years) {
            tracing::warn!(
                mass,
                age_years,
                "non-physical input to sse::evolve_helium_star"
            );
            return invalid_state();
        }
        let age_myr = age_years / 1e6;
        if options.has_winds() {
            let states = evolv::evolve(&self.coeffs, 7, mass, &[age_myr], options);
            states
                .first()
                .map_or_else(invalid_state, |s| to_stellar_state(*s))
        } else {
            to_stellar_state(hrdiag::evolve_helium_star(
                &self.coeffs,
                mass,
                age_myr,
                options,
            ))
        }
    }

    /// Characteristic timescales of a star of initial `mass`; see [`timescales`].
    #[must_use]
    pub fn timescales(&self, mass: f64) -> Option<SseTimescales> {
        if !(mass.is_finite() && mass >= 0.1) {
            return None;
        }
        let c = &self.coeffs;
        let t = track::star(c, 1, mass, mass);
        let ts = &t.tscls;
        Some(SseTimescales {
            main_sequence_myr: t.tm,
            base_giant_branch_myr: ts[1],
            helium_ignition_myr: ts[2],
            base_agb_myr: ts[2] + ts[3],
            thermal_pulse_myr: ts[13],
            remnant_formation_myr: hrdiag::remnant_formation_time(c, &t, mass),
            zams_luminosity: t.lums[1],
            tms_luminosity: t.lums[2],
            end_hg_luminosity: t.lums[3],
            helium_ignition_luminosity: t.lums[4],
            base_agb_luminosity: t.lums[7],
            base_giant_branch_core_mass: t.gb[9],
            base_agb_core_mass: c.mcagbf(mass),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zams_luminosity_solar() {
        // 1 M_sun at Z=0.02: ZAMS luminosity ~0.7 L_sun (faint young Sun)
        let l = zams_luminosity(1.0, Z_SUN);
        assert!(
            (l - 0.74).abs() < 0.1,
            "Solar ZAMS luminosity: {l}, expected ~0.74"
        );
    }

    #[test]
    fn zams_luminosity_increases_with_mass() {
        let l1 = zams_luminosity(1.0, Z_SUN);
        let l5 = zams_luminosity(5.0, Z_SUN);
        let l20 = zams_luminosity(20.0, Z_SUN);
        assert!(l5 > l1, "5 M_sun should be brighter than 1 M_sun");
        assert!(l20 > l5, "20 M_sun should be brighter than 5 M_sun");
    }

    #[test]
    fn zams_luminosity_low_mass() {
        let l = zams_luminosity(0.1, Z_SUN);
        assert!(l > 0.0 && l < 0.01, "0.1 M_sun ZAMS L: {l}");
    }

    #[test]
    fn zams_radius_solar() {
        // 1 M_sun at Z=0.02 should give ~1 R_sun
        let r = zams_radius(1.0, Z_SUN);
        assert!(
            (r - 1.0).abs() < 0.15,
            "Solar ZAMS radius: {r}, expected ~1.0"
        );
    }

    #[test]
    fn zams_radius_increases_with_mass() {
        let r1 = zams_radius(1.0, Z_SUN);
        let r5 = zams_radius(5.0, Z_SUN);
        let r20 = zams_radius(20.0, Z_SUN);
        assert!(r5 > r1);
        assert!(r20 > r5);
    }

    #[test]
    fn zams_temperature_solar() {
        let t = zams_temperature(1.0, Z_SUN);
        // Solar ZAMS T should be near 5772 K (within ~10%)
        assert!(
            (t - 5772.0).abs() < 600.0,
            "Solar ZAMS T: {t} K, expected ~5772"
        );
    }

    #[test]
    fn zams_temperature_hot_for_massive() {
        let t1 = zams_temperature(1.0, Z_SUN);
        let t20 = zams_temperature(20.0, Z_SUN);
        assert!(t20 > t1, "Massive stars should be hotter on ZAMS");
    }

    #[test]
    fn zams_metallicity_effect() {
        // Lower metallicity → slightly higher luminosity (less opacity)
        let l_low_z = zams_luminosity(1.0, 0.001);
        let l_solar = zams_luminosity(1.0, Z_SUN);
        assert!(
            l_low_z > l_solar,
            "Low-Z should be brighter: Z=0.001 → L={l_low_z}, Z=0.02 → L={l_solar}"
        );
    }

    #[test]
    fn zams_properties_roundtrip() {
        let p = zams_properties(1.0, Z_SUN);
        let json = serde_json::to_string(&p).unwrap();
        let back: ZamsProperties = serde_json::from_str(&json).unwrap();
        assert_eq!(back, p);
    }

    #[test]
    fn t_bgb_solar() {
        // Solar t_BGB should be ~10-12 Gyr
        let t = t_bgb(1.0, Z_SUN);
        assert!(
            t > 9_000.0 && t < 13_000.0,
            "Solar t_BGB: {t} Myr, expected ~10000-12000"
        );
    }

    #[test]
    fn t_bgb_massive_shorter() {
        let t1 = t_bgb(1.0, Z_SUN);
        let t10 = t_bgb(10.0, Z_SUN);
        assert!(t10 < t1, "10 M_sun should have shorter t_BGB");
    }

    #[test]
    fn t_bgb_low_mass_longer() {
        let t1 = t_bgb(1.0, Z_SUN);
        let t01 = t_bgb(0.5, Z_SUN);
        assert!(t01 > t1, "0.5 M_sun should have longer t_BGB");
    }

    #[test]
    fn ms_lifetime_solar() {
        // Solar MS lifetime ~10 Gyr
        let t = ms_lifetime(1.0, Z_SUN);
        assert!(
            t > 8e9 && t < 13e9,
            "Solar MS lifetime: {t:.2e} yr, expected ~10 Gyr"
        );
    }

    #[test]
    fn ms_lifetime_less_than_tbgb() {
        for m in [0.5, 1.0, 2.0, 5.0, 10.0, 20.0] {
            let t_ms = ms_lifetime_myr(m, Z_SUN);
            let t_bg = t_bgb(m, Z_SUN);
            assert!(
                t_ms <= t_bg,
                "t_MS should be <= t_BGB for M={m}: t_MS={t_ms}, t_BGB={t_bg}"
            );
        }
    }

    #[test]
    fn ms_lifetime_massive_short() {
        let t = ms_lifetime(20.0, Z_SUN);
        assert!(t < 2e7, "20 M_sun MS lifetime should be < 20 Myr: {t:.2e}");
    }

    #[test]
    fn ms_lifetime_metallicity_effect() {
        // Lower Z → slightly shorter MS lifetime (hotter, more luminous)
        let t_low = ms_lifetime(1.0, 0.001);
        let t_solar = ms_lifetime(1.0, Z_SUN);
        assert!(
            t_low < t_solar,
            "Low-Z should have shorter MS: Z=0.001 → {t_low:.2e}, Z=0.02 → {t_solar:.2e}"
        );
    }

    #[test]
    fn tms_luminosity_brighter_than_zams() {
        // Stars brighten during MS: L_TMS > L_ZAMS
        for m in [0.5, 1.0, 2.0, 5.0, 10.0] {
            let l_z = zams_luminosity(m, Z_SUN);
            let l_t = tms_luminosity(m, Z_SUN);
            assert!(
                l_t > l_z,
                "L_TMS should exceed L_ZAMS for M={m}: L_TMS={l_t}, L_ZAMS={l_z}"
            );
        }
    }

    #[test]
    fn tms_luminosity_solar() {
        // Sun's TMS luminosity should be ~1.5-2× ZAMS
        let l_t = tms_luminosity(1.0, Z_SUN);
        let l_z = zams_luminosity(1.0, Z_SUN);
        let ratio = l_t / l_z;
        assert!(
            ratio > 1.2 && ratio < 4.0,
            "Solar L_TMS/L_ZAMS ratio: {ratio}, expected ~2-3"
        );
    }

    #[test]
    fn tms_radius_at_least_zams() {
        for m in [0.5, 1.0, 2.0, 5.0, 10.0] {
            let r_t = tms_radius(m, Z_SUN);
            let r_z = zams_radius(m, Z_SUN);
            assert!(
                r_t >= r_z,
                "R_TMS should be >= R_ZAMS for M={m}: R_TMS={r_t}, R_ZAMS={r_z}"
            );
        }
    }

    #[test]
    fn tms_radius_low_mass_uses_floor() {
        // Very low mass: R_TMS should be at least 1.5 × R_ZAMS
        let r_tms = tms_radius(0.2, Z_SUN);
        let r_zams = zams_radius(0.2, Z_SUN);
        assert!(
            r_tms >= 1.5 * r_zams * 0.99,
            "Low-mass R_TMS should be >= 1.5*R_ZAMS: R_TMS={r_tms}, 1.5*R_ZAMS={}",
            1.5 * r_zams
        );
    }

    #[test]
    fn tms_radius_continuous_across_threshold() {
        // R_TMS should be roughly continuous across the a62 threshold
        let a62 = rtms_mass_threshold(Z_SUN);
        let r_below = tms_radius(a62 - 0.01, Z_SUN);
        let r_above = tms_radius(a62 + 0.11, Z_SUN);
        let r_mid = tms_radius(a62 + 0.05, Z_SUN);
        // Mid should be between the two endpoints (within transition)
        assert!(
            r_mid > r_below.min(r_above) * 0.5 && r_mid < r_below.max(r_above) * 2.0,
            "R_TMS should be roughly continuous: r_below={r_below}, r_mid={r_mid}, r_above={r_above}"
        );
    }

    #[test]
    fn tms_temperature_solar() {
        let t = tms_temperature(1.0, Z_SUN);
        // Should be roughly in the range of solar temperatures
        assert!(t > 4000.0 && t < 8000.0, "Solar TMS temperature: {t} K");
    }

    #[test]
    fn ms_luminosity_at_tau_0_is_zams() {
        let l = ms_luminosity(1.0, Z_SUN, 0.0);
        let l_z = zams_luminosity(1.0, Z_SUN);
        assert!(
            (l - l_z).abs() < 1e-10,
            "L(τ=0) should equal L_ZAMS: {l} vs {l_z}"
        );
    }

    #[test]
    fn ms_luminosity_at_tau_1_is_tms() {
        let l = ms_luminosity(1.0, Z_SUN, 1.0);
        let l_t = tms_luminosity(1.0, Z_SUN);
        assert!(
            (l - l_t).abs() / l_t < 0.01,
            "L(τ=1) should equal L_TMS: {l} vs {l_t}"
        );
    }

    #[test]
    fn ms_luminosity_monotonically_increases() {
        let mut prev = ms_luminosity(1.0, Z_SUN, 0.0);
        for i in 1..=10 {
            let tau = i as f64 / 10.0;
            let l = ms_luminosity(1.0, Z_SUN, tau);
            assert!(l >= prev, "L should increase: τ={tau}, L={l}, prev={prev}");
            prev = l;
        }
    }

    #[test]
    fn ms_radius_at_tau_0_is_zams() {
        let r = ms_radius(1.0, Z_SUN, 0.0);
        let r_z = zams_radius(1.0, Z_SUN);
        assert!(
            (r - r_z).abs() < 1e-10,
            "R(τ=0) should equal R_ZAMS: {r} vs {r_z}"
        );
    }

    #[test]
    fn ms_properties_solar_midlife() {
        // Sun at age 4.6 Gyr
        let p = ms_properties(1.0, Z_SUN, 4.6e9);
        assert!(p.tau > 0.0 && p.tau < 1.0, "Solar τ: {}", p.tau);
        assert!(p.luminosity_solar > 0.5 && p.luminosity_solar < 2.0);
        assert!(p.radius_solar > 0.5 && p.radius_solar < 2.0);
        assert!(p.temperature_k > 5000.0 && p.temperature_k < 7000.0);
    }

    #[test]
    fn ms_properties_serde_roundtrip() {
        let p = ms_properties(1.0, Z_SUN, 4.6e9);
        let json = serde_json::to_string(&p).unwrap();
        let back: MsProperties = serde_json::from_str(&json).unwrap();
        assert!((back.tau - p.tau).abs() < 1e-15);
        assert!((back.luminosity_solar - p.luminosity_solar).abs() < 1e-15);
        assert!((back.radius_solar - p.radius_solar).abs() < 1e-15);
        assert!((back.temperature_k - p.temperature_k).abs() < 1e-10);
    }

    #[test]
    fn lbgb_solar() {
        // L_BGB for 1 M_sun should be a few L_sun (brighter than TMS)
        let l = lbgb(1.0, Z_SUN);
        let l_tms = tms_luminosity(1.0, Z_SUN);
        assert!(l > l_tms, "L_BGB should exceed L_TMS: {l} vs {l_tms}");
        assert!(l > 1.0 && l < 50.0, "Solar L_BGB: {l}");
    }

    #[test]
    fn lbgb_increases_with_mass() {
        let l1 = lbgb(1.0, Z_SUN);
        let l5 = lbgb(5.0, Z_SUN);
        assert!(l5 > l1, "L_BGB should increase with mass");
    }

    #[test]
    fn rgb_radius_solar() {
        // At L_BGB the star has just left the MS, R ~ 2–3 R_sun
        let l = lbgb(1.0, Z_SUN);
        let r = rgb_radius(1.0, l, Z_SUN);
        assert!(r > 1.5 && r < 10.0, "Solar RGB radius at L_BGB: {r} R_sun");
        // Higher on the RGB, radius becomes much larger
        let r_bright = rgb_radius(1.0, 1000.0, Z_SUN);
        assert!(
            r_bright > 50.0,
            "Solar RGB radius at 1000 L_sun: {r_bright}"
        );
    }

    #[test]
    fn rgb_radius_increases_with_luminosity() {
        let r1 = rgb_radius(1.0, 10.0, Z_SUN);
        let r2 = rgb_radius(1.0, 100.0, Z_SUN);
        assert!(r2 > r1, "RGB radius should increase with luminosity");
    }

    #[test]
    fn mc_fraction_tms_solar() {
        // η = Mc_TMS / Mc_BGB (not Mc/M); ≈ 0.749 at 1 M_sun.
        let mc = mc_fraction_tms(1.0);
        // mctmsf returns the ratio for core mass initialization at HG start
        // For 1 M_sun: ~0.65-0.80 (most of the core processed by TMS)
        assert!(mc > 0.5 && mc < 0.9, "Solar Mc_TMS/M: {mc}");
    }

    #[test]
    fn hg_luminosity_boundaries() {
        let l_tms = tms_luminosity(1.0, Z_SUN);
        let l_bgb = lbgb(1.0, Z_SUN);
        let l_start = hg_luminosity(1.0, Z_SUN, 0.0);
        let l_end = hg_luminosity(1.0, Z_SUN, 1.0);
        assert!(
            (l_start - l_tms).abs() / l_tms < 0.01,
            "HG start should match L_TMS"
        );
        assert!(
            (l_end - l_bgb).abs() / l_bgb < 0.01,
            "HG end should match L_BGB"
        );
    }

    #[test]
    fn hg_radius_increases() {
        let r_start = hg_radius(1.0, Z_SUN, 0.0);
        let r_end = hg_radius(1.0, Z_SUN, 1.0);
        assert!(r_end > r_start, "Radius should grow during HG");
    }

    #[test]
    fn evolve_solar_ms() {
        let s = evolve(1.0, Z_SUN, 4.6e9);
        assert_eq!(s.phase, SsePhase::MainSequence);
        assert!(s.luminosity_solar > 0.5 && s.luminosity_solar < 2.0);
        assert!(s.radius_solar > 0.5 && s.radius_solar < 2.0);
    }

    #[test]
    fn evolve_solar_hg() {
        let t_ms = ms_lifetime(1.0, Z_SUN);
        let s = evolve(1.0, Z_SUN, t_ms * 1.05);
        assert_eq!(s.phase, SsePhase::HertzsprungGap);
        assert!(s.luminosity_solar > tms_luminosity(1.0, Z_SUN));
    }

    #[test]
    fn evolve_solar_rgb() {
        let t = timescales(1.0, Z_SUN).unwrap();
        let mid_gb = 0.5 * (t.base_giant_branch_myr + t.helium_ignition_myr) * 1e6;
        let s = evolve(1.0, Z_SUN, mid_gb);
        assert_eq!(s.phase, SsePhase::RedGiantBranch);
        assert!(s.luminosity_solar > lbgb(1.0, Z_SUN));
        assert!(s.radius_solar > 2.0, "RGB radius: {}", s.radius_solar);
    }

    #[test]
    fn evolve_solar_remnant() {
        let s = evolve(1.0, Z_SUN, 15e10);
        assert_eq!(s.phase, SsePhase::WhiteDwarf);
    }

    #[test]
    fn evolve_massive_remnant() {
        let s = evolve(30.0, Z_SUN, 1e10);
        assert_eq!(s.phase, SsePhase::BlackHole);
    }

    #[test]
    fn evolve_phase_ordering() {
        // Sun should go through MS → HG → RGB → WD in chronological order
        let t_ms = ms_lifetime(1.0, Z_SUN);
        let t_bg = t_bgb(1.0, Z_SUN) * 1e6;

        let s1 = evolve(1.0, Z_SUN, t_ms * 0.5);
        let s2 = evolve(1.0, Z_SUN, t_ms + (t_bg - t_ms) * 0.5);
        let s3 = evolve(1.0, Z_SUN, t_bg * 1.5);

        assert_eq!(s1.phase, SsePhase::MainSequence);
        assert_eq!(s2.phase, SsePhase::HertzsprungGap);
        // s3 could be RGB or remnant depending on RGB duration
        assert!(
            s3.phase == SsePhase::RedGiantBranch || s3.phase == SsePhase::WhiteDwarf,
            "Phase at 1.5×t_BGB: {:?}",
            s3.phase
        );
    }

    #[test]
    fn sse_phase_serde_roundtrip() {
        for phase in [
            SsePhase::MainSequence,
            SsePhase::HertzsprungGap,
            SsePhase::RedGiantBranch,
            SsePhase::CoreHeliumBurning,
            SsePhase::WhiteDwarf,
            SsePhase::NeutronStar,
            SsePhase::BlackHole,
        ] {
            let json = serde_json::to_string(&phase).unwrap();
            let back: SsePhase = serde_json::from_str(&json).unwrap();
            assert_eq!(back, phase);
        }
    }

    #[test]
    fn stellar_state_serde_roundtrip() {
        let s = evolve(1.0, Z_SUN, 4.6e9);
        let json = serde_json::to_string(&s).unwrap();
        let back: StellarState = serde_json::from_str(&json).unwrap();
        assert_eq!(back.phase, s.phase);
        assert!((back.luminosity_solar - s.luminosity_solar).abs() < 1e-10);
    }

    // ── Regression tests against the SSE Fortran (COSMIC SSE_zcnsts.f /
    // SSE_zfuncs.f / SSE_hrdiag.f), reference values from a line-by-line
    // transcription. Each pins one 1.0.1 fix.

    fn close(actual: f64, expected: f64, rel: f64) -> bool {
        ((actual - expected) / expected).abs() < rel
    }

    #[test]
    fn ms_lifetime_has_x_floor() {
        // t_MS = max(x, μ)·t_BGB; x = 0.95 at Z = 0.02, 0.98 at Z = 0.001.
        assert!(close(
            ms_lifetime_myr(1.0, Z_SUN),
            11_003.130_245_837_505,
            1e-9
        ));
        let r = ms_lifetime_myr(1.0, 0.001) / t_bgb(1.0, 0.001);
        assert!((r - 0.98).abs() < 1e-12, "x(Z=0.001) = {r}");
    }

    #[test]
    fn lbgb_matches_sse_off_solar_mass() {
        // The 1.0.0 denominator swap was invisible at exactly 1 M_sun.
        assert!(close(lbgb(0.5, Z_SUN), 0.341_145_160_972_023_8, 1e-9));
        assert!(close(lbgb(2.0, Z_SUN), 20.214_564_713_101_986, 1e-9));
        assert!(close(lbgb(5.0, Z_SUN), 860.660_781_425_838, 1e-9));
    }

    #[test]
    fn rgb_radius_matches_sse_off_solar_mass() {
        // gbp(22)/gbp(23) coefficient split; exact only near 0.7–2 M_sun.
        assert!(close(
            rgb_radius(10.0, 100.0, Z_SUN),
            8.529_514_738_911_045,
            1e-9
        ));
        assert!(close(
            rgb_radius(0.3, 100.0, Z_SUN),
            25.230_437_288_406_91,
            1e-9
        ));
    }

    #[test]
    fn rgb_radius_stays_positive_for_supersolar_z() {
        // z above the fit range is clamped everywhere (was negative at z = 0.04).
        for z in [0.04, 0.05, 0.1] {
            let r = rgb_radius(1.0, 100.0, z);
            assert!(
                (r - rgb_radius(1.0, 100.0, 0.03)).abs() < 1e-12,
                "z={z}: {r}"
            );
        }
    }

    #[test]
    fn ms_track_matches_sse_hrdiag() {
        // (Z, M, τ, L, R) from the SSE hrdiag MS block.
        let cases = [
            // hook applied (M > M_hook)
            (
                Z_SUN,
                2.0,
                0.98,
                26.554_954_841_341_605,
                4.008_245_401_980_898,
            ),
            (
                Z_SUN,
                10.0,
                0.98,
                14_203.530_027_319_155,
                10.922_871_278_974_537,
            ),
            // β/γ terms used across the whole MS; ralpha a70/a71 swap
            (
                Z_SUN,
                1.0,
                0.5,
                1.040_971_408_050_558,
                1.015_737_314_719_435_7,
            ),
            (
                Z_SUN,
                0.5,
                0.9,
                0.118_398_641_658_719_84,
                0.639_600_342_609_299,
            ),
            // lalpha caps for Z > 0.01
            (
                Z_SUN,
                1.1,
                0.5,
                1.615_892_229_062_852_6,
                1.149_568_151_546_898,
            ),
            // a81 ζ³ term at low Z
            (
                0.0001,
                1.4,
                0.9,
                17.022_841_899_637_12,
                1.357_522_553_235_832_8,
            ),
            // degenerate radius floor for very low mass
            (
                0.0001,
                0.1,
                0.1,
                0.001_555_864_461_892_731_2,
                0.142_566_480_805_494_58,
            ),
        ];
        for (z, m, tau, l_ref, r_ref) in cases {
            let l = ms_luminosity(m, z, tau);
            let r = ms_radius(m, z, tau);
            assert!(
                close(l, l_ref, 1e-9),
                "L(Z={z}, M={m}, τ={tau}) = {l}, SSE {l_ref}"
            );
            assert!(
                close(r, r_ref, 1e-9),
                "R(Z={z}, M={m}, τ={tau}) = {r}, SSE {r_ref}"
            );
        }
    }

    #[test]
    fn ms_track_has_no_jumps_before_hook() {
        // 1.0.0 switched the β/γ terms on at τ = 0.95 / 0.99, causing jumps.
        // The genuine hook starts at t = 0.99·t_hook, i.e. τ = 0.99·μ / max(x, μ),
        // which is before τ = 0.99 when x > μ (low Z); stop just short of it.
        for (z, m) in [(0.0001, 0.1), (0.0001, 1.6), (0.001, 1.3), (Z_SUN, 20.0)] {
            let mu = thook_fraction(m, zeta(z));
            let tau_hook = 0.99 * mu / mu.max(tms_floor_fraction(z));
            let mut prev_l = ms_luminosity(m, z, 0.0);
            let mut prev_r = ms_radius(m, z, 0.0);
            for i in 1..=1000 {
                let tau = f64::from(i) / 1000.0;
                if tau >= tau_hook {
                    break;
                }
                let (l, r) = (ms_luminosity(m, z, tau), ms_radius(m, z, tau));
                assert!(
                    (l / prev_l - 1.0).abs() < 0.02,
                    "L jump Z={z} M={m} τ={tau}"
                );
                assert!(
                    (r / prev_r - 1.0).abs() < 0.02,
                    "R jump Z={z} M={m} τ={tau}"
                );
                (prev_l, prev_r) = (l, r);
            }
        }
    }

    #[test]
    fn evolve_core_mass_follows_sse() {
        let cm = SseOptions::without_winds();
        let t = timescales(1.0, Z_SUN).unwrap();
        let t_ms = t.main_sequence_myr * 1e6;
        let t_bg = t.base_giant_branch_myr * 1e6;
        // No core on the MS.
        assert!(
            evolve_with(1.0, Z_SUN, 0.5 * t_ms, &cm)
                .core_mass_fraction
                .abs()
                < f64::EPSILON
        );
        // HG start: η·Mc_BGB ≈ 0.111 M_sun; HG end: Mc_BGB ≈ 0.149 M_sun.
        let hg0 = evolve_with(1.0, Z_SUN, t_ms * 1.000_001, &cm).core_mass_fraction;
        let hg1 = evolve_with(1.0, Z_SUN, t_bg * 0.999_999, &cm).core_mass_fraction;
        assert!((hg0 - 0.111).abs() < 0.005, "Mc/M at HG start: {hg0}");
        assert!(
            (hg1 - t.base_giant_branch_core_mass).abs() < 1e-3,
            "Mc/M at BGB: {hg1}"
        );
        // GB core grows to the He-flash value (~0.47 M_sun) at He ignition.
        let gb_mid = 0.5 * (t.base_giant_branch_myr + t.helium_ignition_myr) * 1e6;
        let gb = evolve_with(1.0, Z_SUN, gb_mid, &cm).core_mass_fraction;
        let flash = evolve_with(1.0, Z_SUN, t.helium_ignition_myr * 1e6 * 0.999_999, &cm)
            .core_mass_fraction;
        assert!(gb > hg1 && gb < flash, "Mc/M on GB: {gb}");
        assert!((flash - 0.47).abs() < 0.03, "Mc at He flash: {flash}");
        // CHeB core grows to Mc,BAGB.
        let bagb = evolve_with(1.0, Z_SUN, t.base_agb_myr * 1e6 * 0.999_999, &cm).core_mass_solar;
        assert!(
            (bagb - t.base_agb_core_mass).abs() < 1e-3,
            "Mc at BAGB: {bagb}"
        );
    }

    #[test]
    fn evolve_core_mass_fraction_bounded() {
        for m in [0.8, 1.5, 2.01, 3.0, 5.0, 10.0, 20.0, 40.0] {
            let t_bg = t_bgb(m, Z_SUN) * 1e6;
            for f in [0.5, 0.97, 0.999, 1.001, 1.05, 1.2] {
                let c = evolve(m, Z_SUN, f * t_bg).core_mass_fraction;
                assert!((0.0..=1.0).contains(&c), "M={m}, t={f}·t_BGB: Mc/M = {c}");
            }
        }
    }

    #[test]
    fn evolve_rejects_non_physical_input() {
        for (m, z, age) in [
            (0.0, Z_SUN, 1e9),
            (-1.0, Z_SUN, 1e9),
            (f64::NAN, Z_SUN, 1e9),
            (f64::INFINITY, Z_SUN, 1e9),
            (1.0, f64::NAN, 1e9),
            (1.0, Z_SUN, f64::NAN),
            (1.0, Z_SUN, -1.0),
        ] {
            let s = evolve(m, z, age);
            assert_eq!(s.phase, SsePhase::MainSequence, "({m}, {z}, {age})");
            assert!(s.luminosity_solar.abs() < f64::EPSILON);
            assert!(s.radius_solar.abs() < f64::EPSILON);
        }
    }

    // ── 1.1.0: full SSE evolution ──────────────────────────────────────

    const GRID_Z: [f64; 4] = [0.0001, 0.001, 0.02, 0.03];
    const GRID_M: [f64; 12] = [
        0.5, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0, 40.0, 100.0,
    ];

    #[test]
    fn stellar_type_kw_roundtrip() {
        for kw in 0..=15 {
            let t = StellarType::from_kw(kw).unwrap();
            assert_eq!(t.kw(), kw);
        }
        assert!(StellarType::from_kw(16).is_none());
        assert_eq!(
            StellarType::CoreHeliumBurning.phase(),
            SsePhase::CoreHeliumBurning
        );
        assert_eq!(
            StellarType::ThermallyPulsingAgb.phase(),
            SsePhase::AsymptoticGiantBranch
        );
        assert_eq!(
            StellarType::OxygenNeonWhiteDwarf.phase(),
            SsePhase::WhiteDwarf
        );
    }

    #[test]
    fn new_types_serde_roundtrip() {
        for kw in 0..=15 {
            let t = StellarType::from_kw(kw).unwrap();
            let back: StellarType =
                serde_json::from_str(&serde_json::to_string(&t).unwrap()).unwrap();
            assert_eq!(back, t);
        }
        for p in [
            SsePhase::AsymptoticGiantBranch,
            SsePhase::NakedHelium,
            SsePhase::MasslessRemnant,
        ] {
            let back: SsePhase = serde_json::from_str(&serde_json::to_string(&p).unwrap()).unwrap();
            assert_eq!(back, p);
        }
        let o = SseOptions {
            white_dwarf_cooling: WhiteDwarfCooling::Mestel,
            ns_bh_mass: NsBhMass::Hurley2000,
            white_dwarf_mass: WhiteDwarfMass::Hpe1995,
            max_neutron_star_mass: 2.5,
            ..SseOptions::default()
        };
        let back: SseOptions = serde_json::from_str(&serde_json::to_string(&o).unwrap()).unwrap();
        assert_eq!(back, o);
        let t = timescales(2.0, Z_SUN).unwrap();
        let back: SseTimescales =
            serde_json::from_str(&serde_json::to_string(&t).unwrap()).unwrap();
        assert_eq!(back, t);
        // serde_json's default float parser may differ by 1 ULP, so compare closely.
        let st = evolve(1.0, Z_SUN, 12.39e9);
        let back: StellarState =
            serde_json::from_str(&serde_json::to_string(&st).unwrap()).unwrap();
        assert_eq!(back.stellar_type, st.stellar_type);
        assert_eq!(back.phase, st.phase);
        for (a, b) in [
            (back.luminosity_solar, st.luminosity_solar),
            (back.radius_solar, st.radius_solar),
            (back.temperature_k, st.temperature_k),
            (back.core_mass_fraction, st.core_mass_fraction),
            (back.mass_solar, st.mass_solar),
            (back.core_mass_solar, st.core_mass_solar),
        ] {
            assert!((a - b).abs() <= 1e-12 * b.abs().max(1.0));
        }
    }

    #[test]
    fn stellar_state_reads_1_0_json() {
        // 1.0.x serialised StellarState without the 1.1.0 fields.
        let json = r#"{"phase":"MainSequence","luminosity_solar":1.0,"radius_solar":1.0,"temperature_k":5772.0,"core_mass_fraction":0.0}"#;
        let s: StellarState = serde_json::from_str(json).unwrap();
        assert_eq!(s.phase, SsePhase::MainSequence);
        assert_eq!(s.stellar_type, StellarType::MainSequence);
        assert!(s.mass_solar.abs() < f64::EPSILON);
    }

    #[test]
    fn timescales_are_ordered() {
        for z in GRID_Z {
            for m in GRID_M {
                let t = timescales(m, z).unwrap();
                assert!(t.main_sequence_myr < t.base_giant_branch_myr, "Z={z} M={m}");
                assert!(
                    t.base_giant_branch_myr <= t.helium_ignition_myr,
                    "Z={z} M={m}"
                );
                assert!(t.helium_ignition_myr < t.base_agb_myr, "Z={z} M={m}");
                assert!(t.remnant_formation_myr > t.main_sequence_myr, "Z={z} M={m}");
                assert!(t.base_agb_core_mass > 0.0, "Z={z} M={m}");
            }
        }
        assert!(timescales(0.05, Z_SUN).is_none());
        assert!(timescales(f64::NAN, Z_SUN).is_none());
    }

    #[test]
    fn evolve_types_never_go_backwards_and_mass_is_kept() {
        let cm = SseOptions::without_winds();
        for z in GRID_Z {
            let model = SseModel::new(z);
            for m in GRID_M {
                let t = model.timescales(m).unwrap();
                let end = t.remnant_formation_myr * 1.5 + 100.0;
                let mut prev = 0;
                for i in 0..=600 {
                    let age = end * f64::from(i) / 600.0;
                    let s = model.evolve_with(m, age * 1e6, &cm);
                    let kw = s.stellar_type.kw();
                    assert!(kw >= prev, "Z={z} M={m}: kw {prev} -> {kw} at {age} Myr");
                    prev = kw;
                    if kw < 10 {
                        assert!(
                            s.luminosity_solar.is_finite() && s.luminosity_solar > 0.0,
                            "Z={z} M={m} age={age} kw={kw}"
                        );
                        assert!(
                            s.radius_solar.is_finite() && s.radius_solar > 0.0,
                            "Z={z} M={m} age={age} kw={kw}"
                        );
                        assert!(
                            (0.0..=1.0).contains(&s.core_mass_fraction),
                            "Z={z} M={m} age={age}"
                        );
                    }
                    if kw < 7 {
                        assert!(
                            (s.mass_solar - m).abs() < 1e-12,
                            "mass changed before remnant"
                        );
                    }
                }
                assert!(prev >= 10, "Z={z} M={m} never became a remnant (kw {prev})");
            }
        }
    }

    #[test]
    fn evolve_is_continuous_across_ms_hg_and_bgb() {
        for z in GRID_Z {
            for m in [1.0, 2.0, 5.0] {
                let t = timescales(m, z).unwrap();
                // Above M_FGB the BGB edge is He ignition, where the CHeB
                // luminosity rises as τ^0.4 (continuous but steep): skip it.
                let mut edges = vec![t.main_sequence_myr];
                if t.helium_ignition_myr > t.base_giant_branch_myr {
                    edges.push(t.base_giant_branch_myr);
                }
                for edge in edges {
                    let a = evolve(m, z, edge * 1e6 * (1.0 - 1e-9));
                    let b = evolve(m, z, edge * 1e6 * (1.0 + 1e-9));
                    assert!(
                        (a.luminosity_solar / b.luminosity_solar - 1.0).abs() < 1e-4,
                        "L jump Z={z} M={m} at {edge}"
                    );
                    assert!(
                        (a.radius_solar / b.radius_solar - 1.0).abs() < 1e-4,
                        "R jump Z={z} M={m} at {edge}"
                    );
                }
            }
        }
    }

    #[test]
    fn model_matches_free_functions() {
        let model = SseModel::new(0.001);
        assert!((model.metallicity() - 0.001).abs() < 1e-15);
        for age in [1e8, 1e9, 5e9, 2e10] {
            assert_eq!(model.evolve(1.3, age), evolve(1.3, 0.001, age));
        }
        assert_eq!(model.timescales(4.0), timescales(4.0, 0.001));
        assert_eq!(SseModel::new(f64::NAN).metallicity(), Z_SUN);
    }

    #[test]
    fn white_dwarf_cools_and_options_apply() {
        let t = timescales(1.0, Z_SUN).unwrap();
        let wd = |dt: f64, o: &SseOptions| {
            evolve_with(1.0, Z_SUN, (t.remnant_formation_myr + dt) * 1e6, o)
        };
        let d = SseOptions::without_winds();
        let (young, old) = (wd(100.0, &d), wd(5000.0, &d));
        assert_eq!(young.stellar_type, StellarType::CarbonOxygenWhiteDwarf);
        assert!(old.luminosity_solar < young.luminosity_solar);
        assert!(young.radius_solar > 0.005 && young.radius_solar < 0.02);
        // Constant mass: the WD carries the whole star; HPE95 gives 0.582 M_sun.
        assert!((young.mass_solar - 1.0).abs() < 1e-9);
        let hpe = SseOptions {
            white_dwarf_mass: WhiteDwarfMass::Hpe1995,
            ..SseOptions::without_winds()
        };
        assert!((wd(100.0, &hpe).mass_solar - 0.582).abs() < 1e-9);
        let mestel = SseOptions {
            white_dwarf_cooling: WhiteDwarfCooling::Mestel,
            ..SseOptions::without_winds()
        };
        assert!((wd(100.0, &mestel).luminosity_solar - young.luminosity_solar).abs() > 1e-6);
    }

    #[test]
    fn compact_remnant_options_apply() {
        let cm = SseOptions::without_winds();
        let t = timescales(20.0, Z_SUN).unwrap();
        let age = (t.remnant_formation_myr + 10.0) * 1e6;
        assert_eq!(
            evolve_with(20.0, Z_SUN, age, &cm).stellar_type,
            StellarType::BlackHole
        );
        let mut o = SseOptions {
            ns_bh_mass: NsBhMass::Hurley2000,
            ..SseOptions::without_winds()
        };
        let ns = evolve_with(20.0, Z_SUN, age, &o);
        assert_eq!(ns.stellar_type, StellarType::NeutronStar);
        assert!(ns.mass_solar > 1.2 && ns.mass_solar < 2.0);
        assert!(ns.temperature_k > 0.0);
        let bh = evolve_with(20.0, Z_SUN, age, &cm);
        assert!(bh.temperature_k.abs() < f64::EPSILON);
        o.max_neutron_star_mass = 1.0;
        assert_eq!(
            evolve_with(20.0, Z_SUN, age, &o).stellar_type,
            StellarType::BlackHole
        );
    }

    #[test]
    fn constant_mass_intermediate_stars_leave_no_remnant() {
        let cm = SseOptions::without_winds();
        // Documented SSE-without-winds behaviour: the AGB core reaches 1.44 M_sun
        // while Mc,BAGB < 1.6 M_sun, so the star is disrupted.
        let t = timescales(3.0, Z_SUN).unwrap();
        let s = evolve_with(3.0, Z_SUN, (t.remnant_formation_myr + 1.0) * 1e6, &cm);
        assert_eq!(s.stellar_type, StellarType::MasslessRemnant);
        assert!(s.mass_solar.abs() < f64::EPSILON);
    }

    #[test]
    fn helium_star_lifecycle() {
        let he = evolve_helium_star(2.0, Z_SUN, 0.0);
        assert_eq!(he.stellar_type, StellarType::NakedHeliumMainSequence);
        let l0 = 1.5262e4 * 2.0_f64.powf(41.0 / 4.0)
            / (0.0469
                + 2.0_f64.powi(6) * (31.18 + 2.0_f64.powf(1.5) * (29.54 + 2.0_f64.powf(1.5))));
        assert!((he.luminosity_solar / l0 - 1.0).abs() < 1e-12);
        let mut prev = 7;
        for i in 1..400 {
            let s = evolve_helium_star(2.0, Z_SUN, f64::from(i) * 1e5);
            assert!(s.stellar_type.kw() >= prev);
            prev = s.stellar_type.kw();
        }
        assert_eq!(prev, 13, "2 M_sun helium star should end as a neutron star");
        // Light helium stars become He white dwarfs at once, as in SSE.
        let light = evolve_helium_star(0.3, Z_SUN, 1e6);
        assert_eq!(light.stellar_type, StellarType::HeliumWhiteDwarf);
    }

    #[test]
    fn low_mass_core_reaches_total_mass() {
        let cm = SseOptions::without_winds();
        // Mc,BAGB > M below ~0.55 M_sun: CHeB turns into a naked helium star.
        let t = timescales(0.5, Z_SUN).unwrap();
        let s = evolve_with(
            0.5,
            Z_SUN,
            0.5 * (t.helium_ignition_myr + t.base_agb_myr) * 1e6,
            &cm,
        );
        assert_eq!(s.phase, SsePhase::CoreHeliumBurning);
        let later = evolve_with(0.5, Z_SUN, (t.base_agb_myr + 1.0) * 1e6, &cm);
        assert_eq!(later.phase, SsePhase::NakedHelium);
    }

    #[test]
    fn below_minimum_mass_holds_tms_state() {
        let cm = SseOptions::without_winds();
        let t_ms = ms_lifetime(0.08, Z_SUN);
        let a = evolve_with(0.08, Z_SUN, t_ms * 2.0, &cm);
        let b = evolve_with(0.08, Z_SUN, t_ms * 10.0, &cm);
        assert_eq!(a, b);
        assert_eq!(a.phase, SsePhase::MainSequence);
    }

    #[test]
    fn hg_luminosity_ends_at_he_ignition_above_mfgb() {
        // Above M_FGB helium ignites in the gap: L_EHG = L_HeI.
        let t = timescales(20.0, Z_SUN).unwrap();
        assert!((hg_luminosity(20.0, Z_SUN, 1.0) - t.helium_ignition_luminosity).abs() < 1e-6);
        assert!((rgb_luminosity(20.0, Z_SUN, 0.5) - t.helium_ignition_luminosity).abs() < 1e-6);
        let t1 = timescales(1.0, Z_SUN).unwrap();
        assert!((rgb_luminosity(1.0, Z_SUN, 0.0) / t1.end_hg_luminosity - 1.0).abs() < 1e-9);
        assert!(
            (rgb_luminosity(1.0, Z_SUN, 1.0) / t1.helium_ignition_luminosity - 1.0).abs() < 1e-9
        );
    }

    #[test]
    fn tms_radius_extrapolates_above_200_at_low_z() {
        let r200 = tms_radius(200.0, 0.0001);
        let r199 = tms_radius(199.0, 0.0001);
        for m in [200.5, 205.0, 210.0, 230.0] {
            let line = r200 + (r200 - r199) * (m - 200.0);
            let expected = line.max(zams_radius(m, 0.0001));
            assert!((tms_radius(m, 0.0001) - expected).abs() < 1e-9, "M={m}");
        }
        // The extrapolated line crosses zero near 245 M_sun; it is floored at R_ZAMS.
        assert!((tms_radius(250.0, 0.0001) - zams_radius(250.0, 0.0001)).abs() < 1e-12);
        let s = evolve(250.0, 0.0001, 1.0e6);
        assert!(s.radius_solar.is_finite() && s.radius_solar > 0.0);
        // Above Z = 0.0008 the fit is used unchanged.
        assert!(tms_radius(250.0, 0.001) > 0.0);
    }

    #[test]
    fn evolve_matches_sse_reference() {
        let cm = SseOptions::without_winds();
        // (Z, M, age Myr, kw, Mc, L, R) from a line-by-line transcription of
        // Hurley's SSE (zcnsts/zfuncs/star/hrdiag/evolv1) at constant mass,
        // itself checked against an interpreter of the original Fortran.
        let cases = [
            (
                0.0001,
                3.0,
                271.041_340_549_352_2,
                3,
                0.447_550_932_808_576_8,
                389.334_190_179_503_37,
                26.318_588_097_215_05,
            ),
            (
                0.0001,
                3.0,
                275.216_261_399_220_8,
                4,
                0.506_509_859_749_099_7,
                488.789_228_775_207_3,
                30.071_418_923_167_922,
            ),
            (
                0.001,
                8.0,
                41.760_027_885_800_866,
                13,
                1.343_005_957_278_159_6,
                2.436_925_289_178_894_6,
                1.4e-5,
            ),
            (
                0.001,
                60.0,
                4.228_017_964_841_125,
                4,
                24.924_998_590_612_475,
                1_355_855.290_719_946_4,
                2_111.272_785_399_871_3,
            ),
            (
                0.001,
                60.0,
                4.749_385_747_959_469,
                6,
                27.436_446_701_963_58,
                2_916_994.172_799_279,
                3_969.530_239_881_258_2,
            ),
            (
                0.02,
                1.0,
                11_656.528_979_458_522,
                3,
                0.151_667_250_689_198_65,
                2.853_322_661_430_947_7,
                2.351_560_450_760_225,
            ),
            (
                0.02,
                1.0,
                12_338.259_960_936_217,
                4,
                0.480_272_235_406_881_9,
                58.642_983_727_500_59,
                12.009_563_064_995_778,
            ),
            (
                0.02,
                1.0,
                12_457.050_196_855_736,
                5,
                0.512_228_320_142_355_4,
                182.910_882_958_193_33,
                26.144_542_234_212_597,
            ),
            (
                0.02,
                1.0,
                12_462.740_144_192_096,
                6,
                0.604_853_243_304_703_5,
                8_040.313_025_600_602_5,
                357.674_096_060_013_9,
            ),
            (
                0.02,
                5.0,
                106.233_747_616_799_62,
                4,
                0.896_155_578_259_039_6,
                1_661.151_530_772_526_5,
                74.119_352_260_114_71,
            ),
            (
                0.02,
                20.0,
                8.784_473_409_582_537,
                4,
                5.758_631_402_712_636,
                135_989.429_329_750_3,
                900.879_325_698_481,
            ),
            (
                0.02,
                20.0,
                9.669_669_457_571_143,
                14,
                5.498_331_689_804_349,
                1e-10,
                2.331_292_636_477_044e-5,
            ),
            (
                0.02,
                100.0,
                3.352_952_133_921_956_3,
                2,
                48.739_969_073_302_014,
                2_995_349.729_106_235,
                704.875_390_698_236_9,
            ),
            (
                0.02,
                100.0,
                3.390_559_729_512_114,
                4,
                50.164_245_515_181_78,
                2_970_237.445_962_178,
                3_910.369_912_938_239,
            ),
            (
                0.03,
                12.0,
                16.787_501_360_938_826,
                2,
                2.781_409_417_353_204_5,
                22_312.729_331_839_5,
                55.216_225_377_021_836,
            ),
            (
                0.03,
                12.0,
                17.001_974_100_519_35,
                4,
                2.894_028_989_877_688_8,
                32_477.866_764_740_353,
                471.438_813_222_968_63,
            ),
        ];
        for (z, m, age_myr, kw, mc, l, r) in cases {
            let s = evolve_with(m, z, age_myr * 1e6, &cm);
            assert_eq!(s.stellar_type.kw(), kw, "Z={z} M={m} t={age_myr}");
            for (name, got, want) in [
                ("Mc", s.core_mass_solar, mc),
                ("L", s.luminosity_solar, l),
                ("R", s.radius_solar, r),
            ] {
                assert!(
                    close(got, want, 1e-9),
                    "{name}(Z={z}, M={m}, t={age_myr}) = {got}, SSE {want}"
                );
            }
        }
    }

    // ── Winds (SSE mlwind + evolv1) ──────────────────────────────────────

    #[test]
    fn evolve_with_winds_matches_sse_reference() {
        // (Z, M, age Myr, kw, M_t, Mc, L, R) from SSE's evolv1 with mlwind
        // (η = 0.5, hewind = 0.5), transcribed independently and checked
        // against an interpreter of the original Fortran.
        let cases = [
            (
                0.02,
                0.5,
                2000.0,
                0,
                0.5,
                0.0,
                0.038_078_781_126_912_68,
                0.460_143_257_793_637_46,
            ),
            (
                0.02,
                1.0,
                1_100.313_024_583_750_6,
                1,
                1.0,
                0.0,
                0.741_017_298_756_341_5,
                0.906_794_758_577_980_2,
            ),
            (
                0.02,
                5.0,
                104.058_976_545_297_33,
                2,
                4.999_983_442_713_582_5,
                0.845_035_914_281_164_9,
                1_426.462_229_845_846_4,
                7.527_118_069_458_274,
            ),
            (
                0.001,
                12.0,
                19.537_354_438_875_48,
                2,
                11.964_023_623_329_123,
                2.748_386_228_337_707,
                32_534.748_454_847_31,
                8.776_642_465_039_545,
            ),
            (
                0.02,
                1.0,
                11_657.138_987_546_474,
                3,
                0.999_405_616_850_829_7,
                0.151_641_651_285_580_88,
                2.850_434_264_237_345,
                2.350_668_123_461_833_4,
            ),
            (
                0.02,
                1.0,
                12_339.525_547_204_66,
                4,
                0.761_436_640_157_304_2,
                0.480_949_699_662_092_7,
                51.337_685_333_886_29,
                10.468_222_467_535_599,
            ),
            (
                0.001,
                20.0,
                10.109_819_514_416_857,
                4,
                19.765_939_025_656_13,
                5.747_493_476_773_757,
                148_169.960_564_789_16,
                35.416_761_015_239_224,
            ),
            (
                0.02,
                3.0,
                473.684_387_326_383_67,
                5,
                2.972_888_007_978_373_3,
                0.671_099_861_263_812_2,
                389.935_640_980_342_5,
                33.055_826_777_369_77,
            ),
            (
                0.001,
                1.5,
                1_936.247_888_581_775,
                6,
                1.386_971_561_202_31,
                0.565_506_098_163_024_2,
                5_301.257_549_702_229,
                162.186_951_679_073_02,
            ),
            (
                0.02,
                2.0,
                1_494.241_831_742_515,
                6,
                1.927_892_695_928_895_3,
                0.546_402_569_501_422_4,
                4_988.750_211_927_553,
                215.173_311_512_381_67,
            ),
            (
                0.02,
                60.0,
                4.076_497_338_889_982,
                7,
                16.918_352_106_540_98,
                0.0,
                384_042.323_335_754_16,
                1.310_985_801_058_075_5,
            ),
            (
                0.03,
                20.0,
                9.278_058_222_886_528,
                8,
                6.746_569_334_677_513,
                4.854_894_601_910_282,
                178_758.934_714_707_5,
                1.110_326_350_611_016_8,
            ),
            (
                0.02,
                1.0,
                12_563.535_794_423_562,
                11,
                0.519_567_762_878_474_5,
                0.519_567_762_878_474_5,
                0.005_392_642_858_839_423,
                0.013_925_310_842_170_815,
            ),
            (
                0.02,
                8.0,
                43.458_805_801_471_62,
                12,
                1.438_013_185_791_016_6,
                1.438_013_185_791_016_6,
                3.059_082_385_166_613_3,
                0.000_493_417_456_921_280_2,
            ),
            (
                0.02,
                20.0,
                10.844_480_056_628_061,
                13,
                2.331_575_346_667_069_2,
                2.331_575_346_667_069_2,
                0.035_265_912_873_921_84,
                1.4e-5,
            ),
            (
                0.0001,
                30.0,
                8.214_381_645_601_506,
                14,
                25.926_128_262_321_12,
                25.926_128_262_321_12,
                1e-10,
                0.000_109_926_783_832_241_56,
            ),
        ];
        for (z, m, age_myr, kw, mt, mc, l, r) in cases {
            let s = evolve(m, z, age_myr * 1e6);
            assert_eq!(s.stellar_type.kw(), kw, "Z={z} M={m} t={age_myr}");
            for (name, got, want) in [
                ("M", s.mass_solar, mt),
                ("Mc", s.core_mass_solar, mc),
                ("L", s.luminosity_solar, l),
                ("R", s.radius_solar, r),
            ] {
                let ok = if want == 0.0 {
                    got == 0.0
                } else {
                    close(got, want, 1e-9)
                };
                assert!(ok, "{name}(Z={z}, M={m}, t={age_myr}) = {got}, SSE {want}");
            }
        }
    }

    #[test]
    fn winds_give_realistic_remnants() {
        // With SSE winds (unlike constant mass) intermediate-mass stars make
        // CO white dwarfs and the Sun ends near 0.52 M_sun.
        for (m, kw, lo, hi) in [
            (1.0, 11, 0.51, 0.53),
            (3.0, 11, 0.70, 0.80),
            (5.0, 11, 0.95, 1.05),
            (20.0, 13, 2.0, 2.6),
            (60.0, 14, 8.0, 15.0),
        ] {
            let s = evolve(m, Z_SUN, 2.0e10);
            assert_eq!(s.stellar_type.kw(), kw, "M={m}");
            assert!(
                s.mass_solar > lo && s.mass_solar < hi,
                "M={m}: remnant {}",
                s.mass_solar
            );
        }
    }

    #[test]
    fn winds_mass_never_increases_and_types_never_go_backwards() {
        let model = SseModel::new(Z_SUN);
        let o = SseOptions::default();
        for m in [0.8, 1.0, 2.5, 8.0, 20.0, 60.0] {
            let ages: Vec<f64> = (0..=200).map(|i| 2.0e10 * f64::from(i) / 200.0).collect();
            let track = model.evolve_track(m, &ages, &o);
            let (mut prev_m, mut prev_kw) = (m, 0);
            for (s, age) in track.iter().zip(&ages) {
                let kw = s.stellar_type.kw();
                assert!(kw >= prev_kw, "M={m}: kw {prev_kw} -> {kw} at {age}");
                if kw < 10 {
                    assert!(s.mass_solar <= prev_m + 1e-12, "M={m}: mass grew at {age}");
                    assert!(s.luminosity_solar.is_finite() && s.radius_solar.is_finite());
                }
                prev_m = s.mass_solar;
                prev_kw = kw;
            }
        }
    }

    #[test]
    fn evolve_track_samples_one_integration() {
        let model = SseModel::new(Z_SUN);
        let o = SseOptions::default();
        let ages: Vec<f64> = (1..=20).map(|i| 1.3e10 * f64::from(i) / 20.0).collect();
        let track = model.evolve_track(1.0, &ages, &o);
        for (t, &a) in track.iter().zip(&ages) {
            let s = model.evolve_with(1.0, a, &o);
            assert_eq!(t.stellar_type, s.stellar_type);
            assert!(close(t.mass_solar, s.mass_solar, 1e-4), "{a}");
            assert!(close(t.luminosity_solar, s.luminosity_solar, 1e-3), "{a}");
        }
        // Unsorted ages are rejected.
        let bad = model.evolve_track(1.0, &[2e9, 1e9], &o);
        assert!(bad.iter().all(|s| s.luminosity_solar == 0.0));
        // Without winds each age is evaluated exactly.
        let cm = SseOptions::without_winds();
        let exact = model.evolve_track(1.0, &ages, &cm);
        for (t, &a) in exact.iter().zip(&ages) {
            assert_eq!(*t, model.evolve_with(1.0, a, &cm));
        }
    }

    #[test]
    fn wind_options() {
        let d = SseOptions::default();
        assert!(d.has_winds());
        assert!((d.reimers_eta - 0.5).abs() < f64::EPSILON);
        assert!((d.helium_wind - 0.5).abs() < f64::EPSILON);
        assert!(!SseOptions::without_winds().has_winds());
        // 1.1.0 JSON written before the wind fields existed still loads.
        let json = r#"{"white_dwarf_cooling":"ModifiedMestel","ns_bh_mass":"Belczynski2002","white_dwarf_mass":"CoreMass","max_neutron_star_mass":3.0}"#;
        let o: SseOptions = serde_json::from_str(json).unwrap();
        assert_eq!(o, d);
        // Weaker Reimers winds leave a heavier white dwarf.
        let weak = SseOptions {
            reimers_eta: 0.2,
            ..SseOptions::default()
        };
        let a = evolve_with(1.0, Z_SUN, 2.0e10, &weak);
        let b = evolve(1.0, Z_SUN, 2.0e10);
        assert!(a.mass_solar > b.mass_solar);
    }

    #[test]
    fn helium_star_loses_mass_with_winds() {
        let s = evolve_helium_star(5.0, Z_SUN, 1.0e6);
        assert_eq!(s.stellar_type, StellarType::NakedHeliumMainSequence);
        assert!(s.mass_solar < 5.0);
        let cm = evolve_helium_star_with(5.0, Z_SUN, 1.0e6, &SseOptions::without_winds());
        assert!((cm.mass_solar - 5.0).abs() < f64::EPSILON);
    }

    #[test]
    fn winds_below_minimum_mass_hold_tms_state() {
        let t_ms = ms_lifetime(0.08, Z_SUN);
        assert_eq!(
            evolve(0.08, Z_SUN, t_ms * 2.0),
            evolve(0.08, Z_SUN, t_ms * 5.0)
        );
    }

    #[test]
    fn zams_zero_mass() {
        assert!(zams_luminosity(0.0, Z_SUN).abs() < f64::EPSILON);
        assert!(zams_radius(0.0, Z_SUN).abs() < f64::EPSILON);
        assert!(zams_temperature(0.0, Z_SUN).abs() < f64::EPSILON);
    }
}
