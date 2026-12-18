"""classification.rs: spectral class and subclass, luminosity class, the HR region and the MK string. An enum's value is its
variant's name."""
import math

import rustsrc

from .luminosity import absolute_bolometric_magnitude
from .num import clamp

globals().update({n: v for n, _, _, v, _ in rustsrc.consts("constants.rs")})


def spectral_class_from_temperature(temperature_k):
    if temperature_k >= T_W_MIN:
        return "W"
    if temperature_k >= T_O_MIN:
        return "O"
    if temperature_k >= T_B_MIN:
        return "B"
    if temperature_k >= T_A_MIN:
        return "A"
    if temperature_k >= T_F_MIN:
        return "F"
    if temperature_k >= T_G_MIN:
        return "G"
    if temperature_k >= T_K_MIN:
        return "K"
    if temperature_k >= T_M_MIN:
        return "M"
    if temperature_k >= T_L_MIN:
        return "L"
    if temperature_k >= T_T_MIN:
        return "T"
    return "Y"


def spectral_subclass(temperature_k):
    t_max, t_min = class_temp_range(spectral_class_from_temperature(temperature_k))
    if t_max <= t_min:
        return 0
    frac = (t_max - temperature_k) / (t_max - t_min)
    sub = clamp(frac * 10.0, 0.0, 9.0)
    sub = 0 if math.isnan(sub) else int(sub)                         # `as u8`: towards zero, a NaN to 0
    return min(sub, 9)


def class_temp_range(class_):
    return {"W": (100_000.0, T_W_MIN), "O": (T_W_MIN, T_O_MIN), "B": (T_O_MIN, T_B_MIN), "A": (T_B_MIN, T_A_MIN),
            "F": (T_A_MIN, T_F_MIN), "G": (T_F_MIN, T_G_MIN), "K": (T_G_MIN, T_K_MIN), "M": (T_K_MIN, T_M_MIN),
            "L": (T_M_MIN, T_L_MIN), "T": (T_L_MIN, T_T_MIN), "Y": (T_T_MIN, 250.0)}[class_]


def format_classification(temperature_k, luminosity_class):
    class_ = spectral_class_from_temperature(temperature_k)
    sub = spectral_subclass(temperature_k)
    return f"{class_}{sub}{luminosity_class}"


def luminosity_class_from_log_g(log_g):
    if log_g < 1.0:
        return "Ia"
    if log_g < 2.0:
        return "II"
    if log_g < 3.5:
        return "III"
    if log_g < 4.0:
        return "IV"
    if log_g < 5.5:
        return "V"
    if log_g < 7.0:
        return "VI"
    return "VII"


def hr_region(temperature_k, luminosity_solar):
    abs_mag = absolute_bolometric_magnitude(luminosity_solar)
    if abs_mag > 10.0:
        return "WhiteDwarfRegion"
    if abs_mag < -4.0:
        return "Supergiant"
    if temperature_k < 5500.0 and abs_mag < 2.0:
        if abs_mag < 0.0:
            return "AsymptoticGiantBranch"
        return "RedGiantBranch"
    if abs_mag > -1.0 and abs_mag < 2.0 and temperature_k > 5500.0 and temperature_k < 8000.0:
        return "HorizontalBranch"
    if temperature_k >= 10_000.0:
        return "MainSequenceHot"
    if temperature_k >= 3700.0:
        return "MainSequenceMid"
    return "MainSequenceCool"
