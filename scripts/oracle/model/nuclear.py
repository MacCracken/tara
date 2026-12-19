"""The nuclear bridge (ADR 009): hydrogen's lines, the weight of a mixture, the energy of a burning, and a supernova's nickel.

tara's own work, so there is no Rust text. The formulas are the textbooks' (Carroll & Ostlie, An Introduction to Modern
Astrophysics, 2nd ed., chapters 5 and 10; Nadyozhin 1994, ApJS 92, 527 for the nickel), with kimiya's functions written out in the
order it computes them. Its atomic weights and Balmer constant are taken as text from lib/kimiya.cyr; they were compared with the
published ones once (port-parity.md).
"""
import math
import re
from fractions import Fraction
from pathlib import Path

import mpfr_ref as M
import rustsrc

from .num import abs_, div, exp, exp_m1

globals().update({n: v for n, _, _, v, _ in rustsrc.consts("constants.rs")})
SERIES = ("Lyman", "Balmer", "Paschen", "Brackett", "Pfund")
LINES = 30                                                   # of a series; higher ones run together in any star
AMU_MEV = 931.49410242                                       # kimiya's, CODATA 2018
HYDROGEN_U = 1.007825031898                                  # kimiya's, AME2020
CARBON_U = 12.0
HELIUM_U = 4.00260325413                                     # AME2020
NICKEL_U = 55.942127761                                      # nickel-56, AME2020
NICKEL_DAYS, COBALT_DAYS = 6.075, 77.236                     # half-lives, NUBASE2020
NICKEL_MEV, COBALT_MEV = 1.721, 3.731                        # a decay's gamma rays and positrons, without its neutrinos: ENSDF
MEV_J = 1.602176634e-13
LN2 = 0.6931471805599453


def _kimiya(pattern):
    text = (Path(__file__).resolve().parents[3] / "lib" / "kimiya.cyr").read_text(encoding="utf-8")
    found = re.search(pattern, text, re.S | re.M)
    if not found:
        raise ValueError(f"lib/kimiya.cyr: no {pattern}")
    return found.group(1)


def _weights():
    cells = re.findall(r"^\s+([\d.]+),", _kimiya(r"^var KM_ELEMENT_ATOMIC_MASS: f64\[118\] = \{(.*?)^\};"), re.M)
    if len(cells) != 118:
        raise ValueError("lib/kimiya.cyr: KM_ELEMENT_ATOMIC_MASS is not 118 cells")
    return [M.from_decimal(x) for x in cells]


WEIGHTS = _weights()
RYDBERG_H = M.from_decimal(_kimiya(r"^const _KM_RYDBERG_HYDROGEN = ([\d.]+);"))          # 1/m, for a nucleus of one proton


def line_nm(lower, upper):
    """The vacuum wavelength of a transition of hydrogen: kimiya rounds n1^2 n2^2 / (R (n2^2 - n1^2)) once, in metres."""
    a, b = lower * lower, upper * upper
    return M.round_exact(Fraction(a * b) / (Fraction(RYDBERG_H) * (b - a))) * 1e9


def hydrogen_lines(series, lambda_min_nm, lambda_max_nm):
    """The lines of the series within the range, the longest first, or None for a range that is not two numbers."""
    if lambda_min_nm != lambda_min_nm or lambda_max_nm != lambda_max_nm:
        return None
    lower = SERIES.index(series) + 1
    lines = [line_nm(lower, lower + k) for k in range(1, LINES + 1)]
    return [x for x in lines if lambda_min_nm <= x <= lambda_max_nm]


def mean_molecular_weight(mixture, ionized):
    """`mixture` is (atomic number, mass fraction) pairs, whose fractions need not add up to 1."""
    whole = particles = 0.0
    for z, x in mixture:
        if not 1 <= z <= 118 or not (x >= 0.0 and math.isfinite(x)):
            return 0.0
        whole += x
        particles += x * float(1 + z if ionized else 1) / WEIGHTS[z - 1]
    return whole / particles if whole > 0.0 and math.isfinite(whole) and particles > 0.0 else 0.0


def process_energy_mev(process):
    """kimiya's q_value adds each side from -0.0, in order, and multiplies the difference."""
    before, after = ([HELIUM_U] * 3, CARBON_U) if process == "TripleAlpha" else ([HYDROGEN_U] * 4, HELIUM_U)
    left = -0.0
    for m in before:
        left += m
    return (left - (-0.0 + after)) * AMU_MEV


def _chain(rate1, rate2, time):
    """The shares of parent, daughter and granddaughter: kimiya's decay_chain_two_step for one atom."""
    first = exp(-rate1 * time)
    gap = rate2 - rate1
    grown = -exp_m1(-abs_(gap) * time) / abs_(gap)
    slow = first if min(rate1, rate2) == rate1 else exp(-rate2 * time)
    second = 1.0 * rate1 * slow * grown
    return first, second, -1.0 * exp_m1(-rate1 * time) - second


def nickel_decay(nickel_mass_solar, age_days):
    """(nickel, cobalt and iron left in solar masses, the power in W), or None for input that is no mass or no age."""
    if not all(x >= 0.0 and math.isfinite(x) for x in (nickel_mass_solar, age_days)):
        return None
    rate1, rate2 = LN2 / NICKEL_DAYS, LN2 / COBALT_DAYS
    nickel, cobalt, iron = _chain(rate1, rate2, age_days)
    atoms = div(nickel_mass_solar * M_SUN, NICKEL_U * AMU)
    heat = nickel * rate1 * NICKEL_MEV + cobalt * rate2 * COBALT_MEV                     # MeV a day for each atom there was
    return (nickel_mass_solar * nickel, nickel_mass_solar * cobalt, nickel_mass_solar * iron, atoms * (heat / 86400.0 * MEV_J))
