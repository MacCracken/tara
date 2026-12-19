"""sse.rs: the ZAMS and TMS anchors, t_BGB and the MS lifetime, the main-sequence track with its hook, the free
giant-branch functions, the types, and the public evolution API."""
import math

import rustsrc

from .num import abs_, clamp, div, ln, log10, max_, min_, powf, powi, sqrt

# The file's consts, by their Rust names, from the spec record: A1 … A26_CONST, XL_*, XR_*, XR84 …, XG1 …, Z_SUN, MS_TAU_MIN.
globals().update({n: v for n, _, _, v, _ in rustsrc.consts("sse.rs")})
T_SUN = {n: v for n, _, _, v, _ in rustsrc.consts("constants.rs")}["T_SUN"]


def coeff(c, zeta):
    return c[0] + zeta * (c[1] + zeta * (c[2] + zeta * (c[3] + zeta * c[4])))


def zeta(z):
    return log10(z / Z_SUN)


def zams_luminosity(mass, z):
    if mass <= 0.0:
        return 0.0
    ze = zeta(clamp(z, 0.0001, 0.03))
    a1 = coeff(A1, ze)
    a2 = coeff(A2, ze)
    a3 = coeff(A3, ze)
    a4 = coeff(A4, ze)
    a5 = coeff(A5, ze)
    a6 = coeff(A6, ze)
    a7 = coeff(A7, ze)

    m55 = powf(mass, 5.5)
    m11 = powi(mass, 11)
    m3 = powi(mass, 3)
    m5 = powi(mass, 5)
    m7 = powi(mass, 7)
    m8 = powi(mass, 8)
    m95 = powf(mass, 9.5)

    num = a1 * m55 + a2 * m11
    den = a3 + m3 + a4 * m5 + a5 * m7 + a6 * m8 + a7 * m95
    return 0.0 if den <= 0.0 else num / den


def zams_radius(mass, z):
    if mass <= 0.0:
        return 0.0
    ze = zeta(clamp(z, 0.0001, 0.03))
    a8 = coeff(A8, ze)
    a9 = coeff(A9, ze)
    a10 = coeff(A10, ze)
    a11 = coeff(A11, ze)
    a12 = coeff(A12, ze)
    a13 = coeff(A13, ze)
    a14 = coeff(A14, ze)
    a15 = coeff(A15, ze)
    a16 = coeff(A16, ze)

    m25 = powf(mass, 2.5)
    m65 = powf(mass, 6.5)
    m11 = powi(mass, 11)
    m19 = powi(mass, 19)
    m195 = powf(mass, 19.5)
    m2 = mass * mass
    m85 = powf(mass, 8.5)
    m185 = powf(mass, 18.5)

    num = a8 * m25 + a9 * m65 + a10 * m11 + a11 * m19 + a12 * m195
    den = a13 + a14 * m2 + a15 * m85 + m185 + a16 * m195
    return 0.0 if den <= 0.0 else num / den


def zams_temperature(mass, z):
    l = zams_luminosity(mass, z)
    r = zams_radius(mass, z)
    if l <= 0.0 or r <= 0.0:
        return 0.0
    return T_SUN * powf(l, 0.25) / sqrt(r)


def zams_properties(mass, z):
    """(luminosity, radius, temperature)."""
    luminosity_solar = zams_luminosity(mass, z)
    radius_solar = zams_radius(mass, z)
    if luminosity_solar > 0.0 and radius_solar > 0.0:
        temperature_k = T_SUN * powf(luminosity_solar, 0.25) / sqrt(radius_solar)
    else:
        temperature_k = 0.0
    return luminosity_solar, radius_solar, temperature_k


def t_bgb(mass, z):
    if mass <= 0.0:
        return 0.0
    ze = zeta(clamp(z, 0.0001, 0.03))
    a17 = coeff(A17, ze)
    a18 = coeff(A18, ze)
    a19 = coeff(A19, ze)
    a20 = coeff(A20, ze)

    m2 = mass * mass
    m4 = m2 * m2
    m55 = powf(mass, 5.5)
    m7 = m4 * m2 * mass

    num = a17 + a18 * m4 + a19 * m55 + m7
    den = a20 * m2 + A21_CONST * m7
    return 0.0 if den <= 0.0 else num / den


def thook_fraction(mass, ze):
    a22 = coeff(A22, ze)
    a24 = coeff(A24, ze)
    a25 = coeff(A25, ze)
    x1 = div(a22, powf(mass, A23_CONST))
    x2 = a24 + div(a25, powf(mass, A26_CONST))
    return max_(1.0 - 0.01 * max_(x1, x2), 0.5)


def tms_floor_fraction(z):
    low_z = min_(0.98 - (100.0 / 7.0) * (z - 0.001), 0.99)
    return max_(max_(0.95 - (10.0 / 3.0) * (z - 0.01), low_z), 0.95)


def ms_lifetime_myr(mass, z):
    t = t_bgb(mass, z)
    if t <= 0.0:
        return 0.0
    z = clamp(z, 0.0001, 0.03)
    return max_(thook_fraction(mass, zeta(z)), tms_floor_fraction(z)) * t


def ms_lifetime(mass, z):
    return ms_lifetime_myr(mass, z) * 1e6


def tms_luminosity(mass, z):
    if mass <= 0.0:
        return 0.0
    ze = zeta(clamp(z, 0.0001, 0.03))
    a30 = coeff(XL_A30, ze)
    # a27 and a28 are multiplied by a30 (see zcnsts.f)
    a27 = coeff(XL_A27R, ze) * a30
    a28 = coeff(XL_A28R, ze) * a30
    a29 = coeff(XL_A29, ze)
    a31 = coeff(XL_A31, ze)
    a32 = coeff(XL_A32, ze)

    num = a27 * powi(mass, 3) + a28 * powi(mass, 4) + a29 * powf(mass, a32 + 1.8)
    den = a30 + a31 * powi(mass, 5) + powf(mass, a32)
    return 0.0 if den <= 0.0 else num / den


def rtms_mass_threshold(z):
    lz = log10(z)
    x = 0.1461 + 0.1237 * (lz + 2.0)
    inner = max_(min_(0.1461, x), 0.097)
    outer = max_(0.097 - 0.1072 * (lz + 3.0), inner)
    return powf(10.0, outer)


def rtms_low_mass(mass, ze):
    a54 = coeff(XR_A54, ze)
    a52 = coeff(XR_A52R, ze) * a54
    a53 = coeff(XR_A53R, ze) * a54
    a55 = coeff(XR_A55, ze)
    a56 = coeff(XR_A56, ze)

    num = a52 + a53 * powf(mass, a55)
    den = a54 + powf(mass, a56)
    return 0.0 if den <= 0.0 else num / den


def rtms_high_mass(mass, ze):
    a58 = coeff(XR_A58, ze)
    a59 = coeff(XR_A59, ze)
    a60 = coeff(XR_A60, ze)
    a61 = coeff(XR_A61, ze)

    num = XR_A57 * powi(mass, 3) + a58 * powf(mass, a61) + a59 * powf(mass, a61 + 1.5)
    den = a60 + powi(mass, 5)
    return 0.0 if den <= 0.0 else num / den


def tms_radius(mass, z):
    if mass <= 0.0:
        return 0.0
    z_clamped = clamp(z, 0.0001, 0.03)
    if mass <= 200.0 or z_clamped >= 0.0008:
        return tms_radius_sse(mass, z_clamped)
    r200 = tms_radius_sse(200.0, z_clamped)
    r199 = tms_radius_sse(199.0, z_clamped)
    return max_(r200 + (r200 - r199) * (mass - 200.0), zams_radius(mass, z_clamped))


def tms_radius_sse(mass, z):
    ze = zeta(z)
    a62 = rtms_mass_threshold(z)
    m2 = a62 + 0.1
    if mass <= a62:
        return max_(rtms_low_mass(mass, ze), 1.5 * zams_radius(mass, z))
    if mass >= m2:
        return rtms_high_mass(mass, ze)
    # Linear interpolation across the transition (SSE a63 -> a64)
    r_at_a62 = rtms_low_mass(a62, ze)
    r_at_m2 = rtms_high_mass(m2, ze)
    return r_at_a62 + ((r_at_m2 - r_at_a62) / 0.1) * (mass - a62)


def tms_temperature(mass, z):
    l = tms_luminosity(mass, z)
    r = tms_radius(mass, z)
    if l <= 0.0 or r <= 0.0:
        return 0.0
    return T_SUN * powf(l, 0.25) / sqrt(r)


def lalpha(mass, ze, z):
    a33 = coeff(XL_A33, ze)
    a34 = coeff(XL_A34, ze)
    a35 = coeff(XL_A35, ze)
    a36 = coeff(XL_A36, ze)
    a39 = max_(0.0977 - ze * (0.231 + 0.0753 * ze), 0.145)
    a40 = min_(0.24 + ze * (0.18 + 0.595 * ze), 0.306 + 0.053 * ze)
    a41 = min_(0.33 + ze * (0.132 + 0.218 * ze), 0.3625 + 0.062 * ze)
    a37 = max_(1.1064 + ze * (0.415 + 0.18 * ze), 0.9)
    a38 = max_(1.19 + ze * (0.377 + 0.176 * ze), 1.0)
    if z > 0.01:
        a37 = min_(a37, 1.0)
        a38 = min_(a38, 1.1)
    a42 = (a33 + a34 * powf(2.0, a36)) / (powf(2.0, 0.4) + a35 * powf(2.0, 1.9))

    if mass >= 2.0:
        return (a33 + a34 * powf(mass, a36)) / (powf(mass, 0.4) + a35 * powf(mass, 1.9))
    if mass <= 0.5:
        return a39
    if mass <= 0.7:
        return a39 + ((0.3 - a39) / 0.2) * (mass - 0.5)
    if mass <= a37:
        return 0.3 + ((a40 - 0.3) / (a37 - 0.7)) * (mass - 0.7)
    if mass <= a38:
        return a40 + ((a41 - a40) / (a38 - a37)) * (mass - a37)
    return a41 + ((a42 - a41) / (2.0 - a38)) * (mass - a38)


def lbeta(mass, ze):
    a43 = coeff(XL_A43, ze)
    a44 = coeff(XL_A44, ze)
    a45 = coeff(XL_A45, ze)
    v = min_(1.5135 + 0.3769 * ze, 1.4)
    a46 = max_(0.6355 - 0.4192 * ze, max_(1.25, v))

    b = a43 - a44 * powf(mass, a45)
    b = max_(b, 0.0)
    if mass > a46 and b > 0.0:
        a1 = a43 - a44 * powf(a46, a45)
        b = max_(a1 - 10.0 * a1 * (mass - a46), 0.0)
    return b


def leta(mass, ze):
    a97 = 10.0 if ze > log10(0.0009 / Z_SUN) else 20.0
    if mass <= 1.0:
        eta = 10.0
    elif mass >= 1.1:
        eta = 20.0
    else:
        eta = 10.0 + 100.0 * (mass - 1.0)
    return min_(eta, a97)


def lhook(mass, ze):
    a47 = coeff(XL_A47, ze)
    a48 = coeff(XL_A48, ze)
    a49 = coeff(XL_A49, ze)
    a50 = coeff(XL_A50, ze)
    v = min_(1.5135 + 0.3769 * ze, 1.4)
    a51 = max_(0.6355 - 0.4192 * ze, max_(1.25, v))
    # zpars(1) = Mhook
    mhook_ = mhook(ze)

    if mass <= mhook_:
        return 0.0
    if mass >= a51:
        return min_(a47 / powf(mass, a48), a49 / powf(mass, a50))
    a2 = min_(a47 / powf(a51, a48), a49 / powf(a51, a50))
    return a2 * powf((mass - mhook_) / (a51 - mhook_), 0.4)


def ralpha(mass, ze):
    a65 = coeff(XR_A65, ze)
    a66 = coeff(XR_A66, ze)
    a67 = coeff(XR_A67, ze)
    a68 = coeff(XR_A68, ze)
    a69 = coeff(XR_A69, ze)
    a72 = coeff(XR_A72, ze)
    a73 = max_(0.0843 - ze * (0.0475 + 0.0352 * ze), 0.065)
    v = 0.0736 + ze * (0.0749 + 0.04426 * ze)
    lz = ze + log10(Z_SUN)
    a74 = min_(v, 0.055) if lz < log10(0.004) else v
    a70 = clamp(1.116 + 0.166 * ze, 0.9, 1.0)
    v = max_(1.477 + 0.296 * ze, min_(-0.308 - 1.046 * ze, 1.6))
    a71 = max_(min_(0.8 - 2.0 * ze, v), 0.8)
    a75 = clamp(0.136 + 0.0352 * ze, 0.091, 0.121)
    a76 = (a65 * powf(a71, a67)) / (a66 + powf(a71, a68))
    # SSE zcnsts.f: if a70 > a71 collapse the a70-a71 segment.
    if a70 > a71:
        a75 = a76
        a70 = a71

    if mass <= 0.5:
        return a73
    if mass <= 0.65:
        return a73 + ((a74 - a73) / 0.15) * (mass - 0.5)
    if mass <= a70:
        return a74 + ((a75 - a74) / (a70 - 0.65)) * (mass - 0.65)
    if mass <= a71:
        return a75 + ((a76 - a75) / (a71 - a70)) * (mass - a70)
    if mass <= a72:
        return (a65 * powf(mass, a67)) / (a66 + powf(mass, a68))
    a5 = (a65 * powf(a72, a67)) / (a66 + powf(a72, a68))
    return a5 + a69 * (mass - a72)


def rbeta(mass, ze, z):
    a77 = coeff(XR_A77, ze)
    a78 = coeff(XR_A78, ze)
    a79 = coeff(XR_A79, ze)
    a80 = coeff(XR_A80, ze)
    v = coeff(XR_A81, ze)
    a81 = max_(v, 0.95) if z > 0.01 else v
    a82 = clamp(1.6 + ze * (0.764 + 0.3322 * ze), 1.4, 1.6)

    if mass <= 1.0:
        b = 1.06
    elif mass <= a82:
        b = 1.06 + ((a81 - 1.06) / (a82 - 1.0)) * (mass - 1.0)
    elif mass <= 2.0:
        b2 = (a77 * powf(2.0, 3.5)) / (a78 + powf(2.0, a79))
        b = a81 + ((b2 - a81) / (2.0 - a82)) * (mass - a82)
    elif mass <= 16.0:
        b = (a77 * powf(mass, 3.5)) / (a78 + powf(mass, a79))
    else:
        b3 = (a77 * powf(16.0, 3.5)) / (a78 + powf(16.0, a79))
        b = b3 + a80 * (mass - 16.0)
    return b - 1.0


def rgamma_coeffs(ze):
    a83 = max_(XR84[0] + ze * (XR84[1] + ze * (XR84[2] + ze * XR84[3])), XR96[0] + ze * (XR96[1] + ze * XR96[2]))

    a84 = max_(min_(XR88[0] + ze * (XR88[1] + ze * (XR88[2] + ze * XR88[3])), 0.0),
               XR99[0] + ze * (XR99[1] + ze * XR99[2]))

    a85_raw = XR92[0] + ze * (XR92[1] + ze * (XR92[2] + ze * XR92[3]))
    a85 = max_(min_(a85_raw, 7.454 + 9.046 * ze), 0.0)

    a86 = min_(XR102[0] + ze * XR102[1], max_(-13.3 - 18.6 * ze, 2.0))
    a87 = clamp(2.493 + 1.1475 * ze, 0.4, 1.5)

    a88_raw = clamp(0.8109 - 0.6282 * ze, 1.0, 1.27)
    a88 = max_(a88_raw, 0.6355 - 0.4192 * ze)

    a89 = max_(-0.2711 - ze * (0.5756 + 0.0838 * ze), 5.855420e-2)
    return a83, a84, a85, a86, a87, a88, a89


def rgamma(mass, ze):
    a83, a84, a85, a86, a87, a88, a89 = rgamma_coeffs(ze)
    if mass > a88 + 0.1:
        return 0.0

    m1 = 1.0
    b1 = max_(a83 + a84 * powf(abs_(m1 - a85), a86), 0.0)

    if mass <= m1:
        g = a83 + a84 * powf(abs_(mass - a85), a86)
    elif mass <= a88:
        denom = a88 - m1
        g = b1 if denom <= 0.0 else b1 + (a89 - b1) * powf((mass - m1) / denom, a87)
    else:
        # Transition: a88 < mass <= a88 + 0.1
        b1_adj = a89 if a88 > m1 else b1
        g = b1_adj - 10.0 * b1_adj * (mass - a88)
    return max_(g, 0.0)


def rhook(mass, ze):
    a90 = coeff(XR_A90, ze)
    a91 = coeff(XR_A91, ze)
    a92 = coeff(XR_A92, ze)
    a93 = coeff(XR_A93, ze)
    a94 = clamp(1.9848 + ze * (1.1386 + 0.3564 * ze), 1.1, 1.25)
    a95 = 0.063 + ze * (0.0481 + 0.00984 * ze)
    a96 = clamp(1.2 + 2.45 * ze, 0.45, 1.3)

    mhook_ = mhook(ze)

    if mass <= mhook_:
        return 0.0
    if mass <= a94:
        denom = a94 - mhook_
        return 0.0 if denom <= 0.0 else a95 * sqrt((mass - mhook_) / denom)
    if mass <= 2.0:
        b2 = (a90 + a91 * powf(2.0, 3.5)) / (a92 * powi(2.0, 3) + powf(2.0, a93)) - 1.0
        denom = 2.0 - a94
        return a95 if denom <= 0.0 else a95 + (b2 - a95) * powf((mass - a94) / denom, a96)
    return (a90 + a91 * powf(mass, 3.5)) / (a92 * powi(mass, 3) + powf(mass, a93)) - 1.0


def mhook(ze):
    return 1.0185 + ze * (0.16015 + ze * 0.0892)


def hook_taus(tau, mu, f_ms):
    t_over_thook = tau * f_ms / mu
    tau1 = min_(t_over_thook, 1.0)
    tau2 = clamp((t_over_thook - 0.99) / 0.01, 0.0, 1.0)
    return tau1, tau2


class MsPoint:
    __slots__ = ("z", "ze", "tau", "tau1", "tau2")

    @staticmethod
    def new(mass, z, tau):
        z = clamp(z, 0.0001, 0.03)
        ze = zeta(z)
        mu = thook_fraction(mass, ze)
        return MsPoint.with_fractions(z, ze, tau, mu, max_(mu, tms_floor_fraction(z)))

    @staticmethod
    def with_fractions(z, ze, tau, mu, f_ms):
        p = MsPoint()
        p.z, p.ze, p.tau = z, ze, clamp(tau, 0.0, 1.0)
        p.tau1, p.tau2 = hook_taus(p.tau, mu, f_ms)
        return p


def ms_luminosity(mass, z, tau):
    return ms_luminosity_at(mass, MsPoint.new(mass, z, tau))


def ms_luminosity_at(mass, p):
    l_zams = zams_luminosity(mass, p.z)
    l_tms = tms_luminosity(mass, p.z)
    if l_zams <= 0.0 or l_tms <= 0.0:
        return 0.0
    ze, tau = p.ze, p.tau
    ell = log10(l_tms / l_zams)
    alpha = lalpha(mass, ze, p.z)
    beta = lbeta(mass, ze)
    eta = leta(mass, ze)
    dell = lhook(mass, ze)
    dtau = p.tau1 * p.tau1 - p.tau2 * p.tau2

    if tau > MS_TAU_MIN:
        xx = alpha * tau + beta * powf(tau, eta) + (ell - alpha - beta) * tau * tau - dell * dtau
    else:
        xx = alpha * tau + (ell - alpha) * tau * tau - dell * dtau
    return l_zams * powf(10.0, xx)


def ms_radius(mass, z, tau):
    return ms_radius_at(mass, MsPoint.new(mass, z, tau))


def ms_radius_at(mass, p):
    r_zams = zams_radius(mass, p.z)
    r_tms = tms_radius(mass, p.z)
    if r_zams <= 0.0 or r_tms <= 0.0:
        return 0.0
    ze, tau = p.ze, p.tau
    rho = log10(r_tms / r_zams)
    alpha = ralpha(mass, ze)
    beta = rbeta(mass, ze, p.z)
    gamma = rgamma(mass, ze)
    delr = rhook(mass, ze)
    dtau = powi(p.tau1, 3) - powi(p.tau2, 3)

    if tau > MS_TAU_MIN:
        xx = alpha * tau \
            + beta * powi(tau, 10) \
            + gamma * powi(tau, 40) \
            + (rho - alpha - beta - gamma) * powi(tau, 3) \
            - delr * dtau
    else:
        xx = alpha * tau + (rho - alpha) * powi(tau, 3) - delr * dtau
    r = r_zams * powf(10.0, xx)

    if mass < mhook(ze) - 0.3:
        hydrogen = 0.76 - 3.0 * p.z
        r_degenerate = 0.0258 * powf(1.0 + hydrogen, 5.0 / 3.0) * powf(mass, -1.0 / 3.0)
        return max_(r, r_degenerate)
    return r


def ms_temperature(mass, z, tau):
    l = ms_luminosity(mass, z, tau)
    r = ms_radius(mass, z, tau)
    if l <= 0.0 or r <= 0.0:
        return 0.0
    return T_SUN * powf(l, 0.25) / sqrt(r)


def ms_properties(mass, z, age_years):
    """(tau, luminosity, radius, temperature)."""
    z = clamp(z, 0.0001, 0.03)
    ze = zeta(z)
    mu = thook_fraction(mass, ze)
    f_ms = max_(mu, tms_floor_fraction(z))
    t_bgb_myr = t_bgb(mass, z)
    t_ms = f_ms * t_bgb_myr * 1e6 if t_bgb_myr > 0.0 else 0.0
    tau = age_years / t_ms if t_ms > 0.0 else 0.0
    return ms_properties_at(mass, MsPoint.with_fractions(z, ze, tau, mu, f_ms))


def ms_properties_at(mass, p):
    luminosity_solar = ms_luminosity_at(mass, p)
    radius_solar = ms_radius_at(mass, p)
    if luminosity_solar > 0.0 and radius_solar > 0.0:
        temperature_k = T_SUN * powf(luminosity_solar, 0.25) / sqrt(radius_solar)
    else:
        temperature_k = 0.0
    return p.tau, luminosity_solar, radius_solar, temperature_k


def coeff4(c, ze):
    return c[0] + ze * (c[1] + ze * (c[2] + ze * c[3]))


def coeff3(c, ze):
    return c[0] + ze * (c[1] + ze * c[2])


def lbgb(mass, z):
    if mass <= 0.0:
        return 0.0
    ze = zeta(clamp(z, 0.0001, 0.03))

    g1 = coeff4(XG1, ze)
    g5 = coeff4(XG5, ze)
    g9 = coeff4(XG9, ze)
    g13 = coeff4(XG13, ze)
    g17 = coeff3(XG17, ze)
    g20 = coeff3(XG20, ze)
    g3 = powf(g9, g20)

    num = g1 * powf(mass, g17) + g5 * powf(mass, XG24)
    den = g3 + g13 * powf(mass, XG23) + powf(mass, g20)
    return 0.0 if den <= 0.0 else num / den


def rgb_radius(mass, luminosity_solar, z):
    if mass <= 0.0 or luminosity_solar <= 0.0:
        return 0.0
    z = clamp(z, 0.0001, 0.03)
    ze = zeta(z)

    lz = ze + log10(Z_SUN)
    v = powf(10.0, -4.6739 - 0.9394 * lz)
    a17 = min_(max_(v, -0.04167 + 55.67 * z), 0.4771 - 9329.21 * powf(z, 2.94))
    a18 = min_(0.397 + ze * (0.28826 + 0.5293 * ze), 0.54)
    lz = ze + log10(Z_SUN)
    v = powf(10.0, max_(-2.2794 - lz * (1.5175 + 0.254 * lz), -0.1451))
    a19 = max_(v, 0.7307 + 14265.1 * powf(z, 3.395)) if z > 0.004 else v

    g20 = XG45[0] + ze * (XG45[1] + ze * (XG45[2] + ze * (XG45[3] + ze * (XG45[4] + ze * XG45[5]))))
    g21 = coeff(XG51, ze)
    g22 = XG56[0] + ze * (XG56[1] + ze * (XG56[2] + ze * (XG56[3] + ze * (XG56[4] + ze * XG56[5]))))
    g23 = coeff(XG62, ze)

    a1_rgb = min_(g20 / powf(mass, g21), g22 / powf(mass, g23))
    return a1_rgb * (powf(luminosity_solar, a18) + a17 * powf(luminosity_solar, a19))


def mc_fraction_tms(mass):
    from . import giant
    return 0.0 if mass <= 0.0 else giant.mctmsf(mass)


def hg_luminosity(mass, z, tau_hg):
    from . import giant, track
    if mass != mass or mass <= 0.0:
        return 0.0
    tau = clamp(tau_hg, 0.0, 1.0)
    c = giant.GbCoeffs(z)
    t = track.star(c, 1, mass, mass)
    return t.lums[2] * powf(div(t.lums[3], t.lums[2]), tau)


def hg_radius(mass, z, tau_hg):
    from . import giant, track
    if mass != mass or mass <= 0.0:
        return 0.0
    tau = clamp(tau_hg, 0.0, 1.0)
    c = giant.GbCoeffs(z)
    t = track.star(c, 1, mass, mass)
    rtms = tms_radius(mass, c.z)
    rg = c.rgbf(mass, t.lums[3])
    zp = c.zp
    if mass <= zp[3]:
        rx = rg
    else:
        rmin = c.rminf(mass)
        ry = c.ragbf(mass, t.lums[4], zp[2])
        rx = min_(rmin, ry)
        if mass <= 12.0:
            texp = ln(mass / 12.0) / ln(zp[3] / 12.0)
            rx = rmin * powf(rg / rmin, texp)
        if c.tblf(mass, zp[2], zp[3]) < 1.0e-14:
            rx = ry
    return rtms * powf(rx / rtms, tau)


def rgb_luminosity(mass, z, tau_rgb):
    from . import giant, track
    if mass != mass or mass <= 0.0:
        return 0.0
    tau = clamp(tau_rgb, 0.0, 1.0)
    c = giant.GbCoeffs(z)
    t = track.star(c, 1, mass, mass)
    ts = t.tscls
    if ts[2] <= ts[1] or mass < 0.1:
        return t.lums[4]
    age = ts[1] + tau * (ts[2] - ts[1])
    return giant.lgbtf(age, t.gb[1], t.gb, ts[4], ts[5], ts[6])


# ── the public API ──────────────────────────────────────────────────────────────────────────────────────────────────

class StellarType:
    """A type is its kw number here, and NAMES its variants in that order."""
    NAMES = next([v[0] for v in e[4]] for e in rustsrc.enums("sse.rs") if e[0] == "StellarType")

    def phase(self):
        if self in (0, 1):
            return "MainSequence"
        if self == 2:
            return "HertzsprungGap"
        if self == 3:
            return "RedGiantBranch"
        if self == 4:
            return "CoreHeliumBurning"
        if self in (5, 6):
            return "AsymptoticGiantBranch"
        if self in (7, 8, 9):
            return "NakedHelium"
        if self in (10, 11, 12):
            return "WhiteDwarf"
        return {13: "NeutronStar", 14: "BlackHole", 15: "MasslessRemnant"}[self]


class SseOptions:
    """Hurley's evolve.in defaults. The enums are their variant names."""

    def __init__(self, reimers_eta=0.5, helium_wind=0.5, white_dwarf_cooling="ModifiedMestel",
                 ns_bh_mass="Belczynski2002", white_dwarf_mass="CoreMass", max_neutron_star_mass=3.0):
        self.reimers_eta, self.helium_wind = reimers_eta, helium_wind
        self.white_dwarf_cooling, self.ns_bh_mass = white_dwarf_cooling, ns_bh_mass
        self.white_dwarf_mass, self.max_neutron_star_mass = white_dwarf_mass, max_neutron_star_mass

    def has_winds(self):
        return self.reimers_eta > 1.0e-14


def valid_evolve_input(mass, z, age_years):
    return math.isfinite(mass) and mass > 0.0 and age_years == age_years and age_years >= 0.0 and z == z


# An invalid input's state: (kw, luminosity, radius, temperature, core mass fraction, mass, core mass).
INVALID_STATE = (1, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)


def to_stellar_state(s):
    """The public state of an evaluator state, as (kw, luminosity, radius, temperature, core mass fraction, mass, core
    mass); the stellar type and the phase follow from kw."""
    has_photosphere = s.kw not in (14, 15)
    if has_photosphere and s.lum > 0.0 and s.r > 0.0:
        temperature_k = T_SUN * powf(s.lum, 0.25) / sqrt(s.r)
    else:
        temperature_k = 0.0
    fraction = clamp(s.mc / s.mt, 0.0, 1.0) if s.mt > 0.0 and s.kw != 15 else 0.0
    return s.kw, s.lum, s.r, temperature_k, fraction, s.mt, 0.0 if s.kw == 15 else s.mc


class SseModel:
    def __init__(self, z):
        from . import giant
        self.coeffs = giant.GbCoeffs(Z_SUN if z != z else z)

    def evolve_with(self, mass, age_years, options):
        from . import evolv, hrdiag
        if not valid_evolve_input(mass, self.coeffs.z, age_years):
            return INVALID_STATE
        age_myr = age_years / 1e6
        if options.has_winds() and mass >= 0.1:
            return to_stellar_state(evolv.evolve(self.coeffs, 1, mass, [age_myr], options)[0])
        return to_stellar_state(hrdiag.evolve(self.coeffs, mass, age_myr, options))

    def evolve_track(self, mass, ages_years, options):
        from . import evolv, hrdiag
        ordered = all(a <= b for a, b in zip(ages_years, ages_years[1:]))
        if not (ordered and all(valid_evolve_input(mass, self.coeffs.z, a) for a in ages_years)):
            return [INVALID_STATE] * len(ages_years)
        if options.has_winds() and mass >= 0.1:
            ages_myr = [a / 1e6 for a in ages_years]
            return [to_stellar_state(s) for s in evolv.evolve(self.coeffs, 1, mass, ages_myr, options)]
        return [to_stellar_state(hrdiag.evolve(self.coeffs, mass, a / 1e6, options)) for a in ages_years]

    def evolve_helium_star_with(self, mass, age_years, options):
        from . import evolv, hrdiag
        if not valid_evolve_input(mass, self.coeffs.z, age_years):
            return INVALID_STATE
        age_myr = age_years / 1e6
        if options.has_winds():
            return to_stellar_state(evolv.evolve(self.coeffs, 7, mass, [age_myr], options)[0])
        return to_stellar_state(hrdiag.evolve_helium_star(self.coeffs, mass, age_myr, options))

    def timescales(self, mass):
        """SseTimescales' thirteen fields in order, or None."""
        from . import hrdiag, track
        if not (math.isfinite(mass) and mass >= 0.1):
            return None
        c = self.coeffs
        t = track.star(c, 1, mass, mass)
        ts = t.tscls
        return (t.tm, ts[1], ts[2], ts[2] + ts[3], ts[13], hrdiag.remnant_formation_time(c, t, mass), t.lums[1], t.lums[2],
                t.lums[3], t.lums[4], t.lums[7], t.gb[9], c.mcagbf(mass))
