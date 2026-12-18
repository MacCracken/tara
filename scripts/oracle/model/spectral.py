"""spectral.rs: the Planck function, Doppler shifts, thermal broadening and line profiles."""
import math

import rustsrc

from .num import abs_, clamp, div, exp, exp_m1, ln, max_, powf, powi, sqrt

globals().update({n: v for n, _, _, v, _ in rustsrc.consts("constants.rs")})


def planck_radiance(wavelength_m, temperature_k):
    if not (wavelength_m > 0.0 and temperature_k > 0.0):
        return 0.0
    c, h, kb = C, H, K_B
    numerator = div(2.0 * h * c * c, powi(wavelength_m, 5))
    exponent = div(h * c, wavelength_m * kb * temperature_k)
    if exponent > 700.0:
        return 0.0
    denominator = exp_m1(exponent) if exponent < 1.0 else exp(exponent) - 1.0
    return div(numerator, denominator)


def planck_radiance_nm(wavelength_nm, temperature_k):
    return planck_radiance(wavelength_nm * 1e-9, temperature_k)


def doppler_shift(rest_wavelength, radial_velocity_ms):
    return rest_wavelength * (1.0 + radial_velocity_ms / C)


def doppler_shift_relativistic(rest_wavelength, radial_velocity_ms):
    beta = radial_velocity_ms / C
    if abs_(beta) >= 1.0:
        return 0.0
    return rest_wavelength * sqrt((1.0 + beta) / (1.0 - beta))


def thermal_broadening(rest_wavelength_m, temperature_k, atom_mass_kg):
    if temperature_k <= 0.0 or atom_mass_kg <= 0.0 or rest_wavelength_m <= 0.0:
        return 0.0
    return rest_wavelength_m / C * sqrt(K_B * temperature_k / atom_mass_kg)


def gaussian_profile(wavelength, center, sigma):
    if sigma <= 0.0:
        return 0.0
    norm = 1.0 / (sigma * sqrt(2.0 * math.pi))
    x = (wavelength - center) / sigma
    return norm * exp(-0.5 * x * x)


def lorentzian_profile(wavelength, center, gamma):
    if gamma <= 0.0:
        return 0.0
    dx = wavelength - center
    return div(gamma / math.pi, dx * dx + gamma * gamma)


def pseudo_voigt_profile(wavelength, center, sigma_g, gamma_l):
    if sigma_g <= 0.0 and gamma_l <= 0.0:
        return 0.0
    f_g = 2.0 * sqrt(ln(2.0)) * max_(sigma_g, 1e-30)
    f_l = 2.0 * max_(gamma_l, 1e-30)
    f = powf(powi(f_g, 5)
             + 2.692_69 * powi(f_g, 4) * f_l
             + 2.428_43 * powi(f_g, 3) * powi(f_l, 2)
             + 4.471_63 * powi(f_g, 2) * powi(f_l, 3)
             + 0.078_42 * f_g * powi(f_l, 4)
             + powi(f_l, 5), 0.2)
    ratio = f_l / f
    eta = 1.366_03 * ratio - 0.477_19 * powi(ratio, 2) + 0.111_16 * powi(ratio, 3)
    eta = clamp(eta, 0.0, 1.0)
    sigma_total = f / (2.0 * sqrt(ln(2.0)))
    gamma_total = f / 2.0
    return (eta * lorentzian_profile(wavelength, center, gamma_total)
            + (1.0 - eta) * gaussian_profile(wavelength, center, sigma_total))
