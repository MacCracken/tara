"""atmosphere.rs: effective temperature, surface gravity, the grey atmosphere, opacities, scale height, limb darkening."""
import math

import rustsrc

from .num import clamp, div, log10, powf, powi

globals().update({n: v for n, _, _, v, _ in rustsrc.consts("constants.rs")})


def effective_temperature(luminosity_w, radius_m):
    if luminosity_w <= 0.0 or radius_m <= 0.0:
        return 0.0
    flux = div(luminosity_w, 4.0 * math.pi * radius_m * radius_m)
    return powf(flux / SIGMA_SB, 0.25)


def log_surface_gravity(mass_solar, radius_solar):
    if mass_solar <= 0.0 or radius_solar <= 0.0:
        return 0.0
    m_kg = mass_solar * M_SUN
    r_m = radius_solar * R_SUN
    g_si = div(G * m_kg, r_m * r_m)
    return log10(g_si * 100.0)


def grey_atmosphere_temperature(t_eff, optical_depth):
    return powf(0.75 * powi(t_eff, 4) * (optical_depth + 2.0 / 3.0), 0.25)


def kramers_opacity(density_gcc, temperature_k, x, z):
    if temperature_k <= 0.0:
        return 0.0
    return 4.34e25 * (1.0 + x) * z * density_gcc * powf(temperature_k, -3.5)


def electron_scattering_opacity(hydrogen_fraction):
    return 0.2 * (1.0 + hydrogen_fraction)


def scale_height(temperature_k, mean_molecular_weight, gravity_ms2):
    if mean_molecular_weight <= 0.0 or gravity_ms2 <= 0.0:
        return 0.0
    return div(K_B * temperature_k, mean_molecular_weight * AMU * gravity_ms2)


def limb_darkening_linear(mu, u):
    return clamp(1.0 - u * (1.0 - mu), 0.0, 1.0)


def limb_darkening_quadratic(mu, a, b):
    omu = 1.0 - mu
    return clamp(1.0 - a * omu - b * omu * omu, 0.0, 1.0)
