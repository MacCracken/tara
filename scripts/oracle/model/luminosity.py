"""luminosity.rs: Stefan-Boltzmann luminosity, magnitudes, the distance modulus and the bolometric correction."""
import math

import rustsrc

from .num import log10, powf, powi

for _f in ("constants.rs", "luminosity.rs"):
    globals().update({n: v for n, _, _, v, _ in rustsrc.consts(_f)})


def luminosity_from_radius_temp(radius_m, temperature_k):
    return 4.0 * math.pi * radius_m * radius_m * SIGMA_SB * powi(temperature_k, 4)


def luminosity_solar(radius_solar, temperature_k):
    r_m = radius_solar * R_SUN
    return luminosity_from_radius_temp(r_m, temperature_k) / L_SUN


def absolute_bolometric_magnitude(luminosity_solar):
    if luminosity_solar <= 0.0:
        return math.inf
    return M_BOL_SUN - 2.5 * log10(luminosity_solar)


def luminosity_from_abs_bol_mag(absolute_bol_mag):
    return powf(10.0, (M_BOL_SUN - absolute_bol_mag) / 2.5)


def distance_modulus(distance_pc):
    if distance_pc <= 0.0:
        return -math.inf
    return 5.0 * log10(distance_pc / 10.0)


def distance_from_modulus(modulus):
    return 10.0 * powf(10.0, modulus / 5.0)


def apparent_magnitude(absolute_mag, distance_pc):
    return absolute_mag + distance_modulus(distance_pc)


def absolute_magnitude(apparent_mag, distance_pc):
    return apparent_mag - distance_modulus(distance_pc)


def horner(c, x):
    acc = 0.0
    for k in reversed(c):
        acc = acc * x + k
    return acc


def bolometric_correction(temperature_k):
    if math.isnan(temperature_k) or temperature_k <= 0.0:
        return 0.0
    lt = log10(temperature_k)
    if lt < 3.70:
        return horner(BC_COOL, lt)
    if lt < 3.90:
        return horner(BC_MID, lt)
    return horner(BC_HOT, lt)
