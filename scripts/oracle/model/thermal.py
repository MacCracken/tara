"""The thermal bridge (ADR 008): how much of a gas is ionised, and how much of its hydrogen is in the second level.

tara's own work, so there is no Rust text. The laws are Saha's and Boltzmann's as Carroll & Ostlie write them (An Introduction to
Modern Astrophysics, 2nd ed., equations 8.6 and 8.9), with ushma's two functions (`us_boltzmann_ratio`,
`us_partition_translational`) written out in the order it computes them.
"""
import math

import rustsrc

from .num import div, exp, powf

globals().update({n: v for n, _, _, v, _ in rustsrc.consts("constants.rs")})
EV_J = 1.602176634e-19                                       # exact, SI 2019
M_E = 9.1093837139e-31                                       # kg, CODATA 2022
IONIZATION_EV = 13.598434599702                              # hydrogen's, NIST ASD
SECOND_LEVEL_EV = 10.19882993                                # the mean of NIST's 2s, 2p 1/2 and 2p 3/2 by their weights


def usable(x):
    return x > 0.0 and math.isfinite(x)


def boltzmann(energy_ev, temperature_k):
    """us_boltzmann_ratio from a ground level at 0."""
    return exp(div(-(energy_ev * EV_J - 0.0), K_B * temperature_k))


def translational(temperature_k):
    """us_partition_translational of an electron in a cubic metre."""
    wave2 = div(H * H, 2.0 * math.pi * M_E * K_B * temperature_k)
    return div(1.0, powf(wave2, 1.5))


def saha_ratio(temperature_k, p_e, ionization_ev, lower, upper):
    if not (usable(temperature_k) and usable(p_e) and usable(lower) and usable(upper)):
        return 0.0
    electrons = div(p_e, K_B * temperature_k)
    states = div(translational(temperature_k), electrons)
    return 2.0 * upper / lower * states * boltzmann(ionization_ev, temperature_k)


def hydrogen_ionization(temperature_k, p_e):
    ratio = saha_ratio(temperature_k, p_e, IONIZATION_EV, 2.0, 1.0)
    return 1.0 if ratio == math.inf else ratio / (1.0 + ratio)


def hydrogen_excitation(temperature_k):
    if not usable(temperature_k):
        return 0.0
    ratio = 4.0 * boltzmann(SECOND_LEVEL_EV, temperature_k)
    return ratio / (1.0 + ratio)


def balmer_strength(temperature_k, p_e):
    if not usable(p_e):
        return 0.0
    ratio = saha_ratio(temperature_k, p_e, IONIZATION_EV, 2.0, 1.0)
    return hydrogen_excitation(temperature_k) / (1.0 + ratio)
