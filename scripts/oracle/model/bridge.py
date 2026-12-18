"""bridge.rs: conversions between primitive values of other crates and tara's."""
import rustsrc

from .num import clamp, exp

globals().update({n: v for n, _, _, v, _ in rustsrc.consts("constants.rs")})


def stellar_mass_solar_to_mu(mass_solar):
    return mass_solar * GM_SUN


def luminosity_class_to_abs_magnitude(luminosity_class):
    return {"Ia": -7.0, "Ib": -5.0, "II": -3.0, "III": 0.0, "IV": 2.0, "V": 5.0, "VI": 10.0, "VII": 15.0}[luminosity_class]


def temperature_to_peak_wavelength_nm(temperature_k):
    if temperature_k <= 0.0:
        return 0.0
    return WIEN_B_NM / temperature_k


def surface_gravity_to_limb_darkening(log_g):
    return clamp(0.6 - 0.1 * (log_g - 4.0), 0.2, 0.9)


def composition_to_lifetime_scale(hydrogen_fraction):
    if hydrogen_fraction <= 0.0:
        return 0.0
    return clamp(hydrogen_fraction / 0.74, 0.0, 2.0)


def core_temp_to_cno_fraction(core_temperature_k):
    t_mk = core_temperature_k / 1e6
    x = (t_mk - 17.0) / 3.0
    return 1.0 / (1.0 + exp(-x))
