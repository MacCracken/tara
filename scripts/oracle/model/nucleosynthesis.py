"""nucleosynthesis.rs: the pp, CNO and triple-alpha rates, and the pp chain's branches. An enum's value is its variant's name."""
import rustsrc

from .num import div, exp, powf, powi

globals().update({n: v for n, _, _, v, _ in rustsrc.consts("nucleosynthesis.rs")})


def pp_chain_rate(density_gcc, hydrogen_fraction, temperature_k):
    if not (density_gcc > 0.0 and hydrogen_fraction > 0.0 and temperature_k > 0.0):
        return 0.0
    x = hydrogen_fraction / RATE_REF_X
    return PP_REF_RATE * (density_gcc / RATE_REF_DENSITY_GCC) * x * x * powi(temperature_k / RATE_REF_T_K, 4)


def cno_cycle_rate(density_gcc, hydrogen_fraction, cno_fraction, temperature_k):
    if not (density_gcc > 0.0 and hydrogen_fraction > 0.0 and cno_fraction > 0.0 and temperature_k > 0.0):
        return 0.0
    return (CNO_REF_RATE * (density_gcc / RATE_REF_DENSITY_GCC) * (hydrogen_fraction / RATE_REF_X)
            * (cno_fraction / RATE_REF_X_CNO) * powf(temperature_k / RATE_REF_T_K, CNO_T_EXPONENT))


def triple_alpha_rate(density_gcc, helium_fraction, temperature_k):
    if not (density_gcc > 0.0 and helium_fraction > 0.0 and temperature_k > 0.0):
        return 0.0
    t8 = temperature_k / 1e8
    return 3.86e11 * density_gcc * density_gcc * powi(helium_fraction, 3) * powi(t8, -3) * exp(div(-44.027, t8))


def dominant_process(core_temperature_k):
    t_mk = core_temperature_k / 1e6
    if t_mk < 17.0:
        return "PpChain"
    if t_mk < 100.0:
        return "CnoCycle"
    return "TripleAlpha"


def pp_branch_fractions(core_temperature_k):
    t_mk = core_temperature_k / 1e6
    if t_mk < 10.0:
        return 0.98, 0.02, 0.0
    if t_mk < 14.0:
        f = (t_mk - 10.0) / 4.0
        ppi = 0.98 - 0.65 * f
        ppii = 0.02 + 0.65 * f
        return ppi, ppii, 0.0
    if t_mk < 23.0:
        f = (t_mk - 14.0) / 9.0
        return 0.33 - 0.30 * f, 0.67 - 0.17 * f, 0.0 + 0.47 * f
    return 0.03, 0.50, 0.47
