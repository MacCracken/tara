"""evolution.rs: the mass-luminosity relation, the main-sequence lifetime, and the phases and remnants that follow from them.
An enum's value is its variant's name."""
import rustsrc

from .num import clamp, min_, powf

globals().update({n: v for n, _, _, v, _ in rustsrc.consts("evolution.rs")})


def mass_luminosity(mass_solar):
    if mass_solar <= 0.0:
        return 0.0
    if mass_solar < 0.43:
        return 0.23 * powf(mass_solar, 2.3)
    if mass_solar < 2.0:
        return powf(mass_solar, 4.0)
    if mass_solar < 55.0:
        return 1.4 * powf(mass_solar, 3.5)
    return 32_000.0 * mass_solar


def main_sequence_lifetime(mass_solar):
    if mass_solar <= 0.0:
        return 0.0
    l = mass_luminosity(mass_solar)
    if l <= 0.0:
        return 0.0
    return 1e10 * mass_solar / l


def remnant_type(initial_mass_solar):
    if initial_mass_solar < 8.0:
        return "WhiteDwarf"
    if initial_mass_solar < 25.0:
        return "NeutronStar"
    return "BlackHole"


def white_dwarf_mass(initial_mass_solar):
    return clamp(0.109 * initial_mass_solar + 0.394, 0.0, CHANDRASEKHAR_LIMIT)


def evolutionary_phase(mass_solar, age_years):
    if mass_solar <= 0.0 or age_years < 0.0:
        return "PreMainSequence"
    t_ms = main_sequence_lifetime(mass_solar)
    F_PMS = 0.0005
    F_ZAMS = 0.001
    F_SUBGIANT = 1.1
    F_RGB = 1.3
    F_HB = 1.4
    F_AGB = 1.5
    F_POST_AGB = 1.6
    t_pms = min_(1e6, t_ms * F_PMS)
    if age_years < t_pms:
        return "PreMainSequence"
    if age_years < t_ms * F_ZAMS:
        return "ZeroAgeMainSequence"
    if age_years < t_ms:
        return "MainSequence"
    if age_years < t_ms * F_SUBGIANT:
        return "Subgiant"
    if age_years < t_ms * F_RGB:
        return "RedGiant"
    if age_years < t_ms * F_HB:
        return "HorizontalBranch"
    if age_years < t_ms * F_AGB:
        return "AsymptoticGiantBranch"
    if age_years < t_ms * F_POST_AGB and mass_solar < 8.0:
        return "PostAgb"
    if mass_solar < 8.0:
        return "WhiteDwarf"
    if mass_solar < 25.0:
        return "NeutronStar"
    return "BlackHole"
