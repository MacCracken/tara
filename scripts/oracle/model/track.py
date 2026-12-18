"""sse/track.rs: SSE `star.f`. Arrays are 1-based (D11); like COSMIC, masses above 100 are not capped."""
from . import sse
from .giant import MCH, lmcgbf, lzhef, mcgbf, mcgbtf, t_at_core_mass, themsf
from .num import abs_, div, max_, min_, powf, powi


class Track:
    __slots__ = ("tm", "tn", "tscls", "lums", "gb")

    def __init__(self):
        self.tm = self.tn = 0.0
        self.tscls, self.lums, self.gb = [0.0] * 15, [0.0] * 9, [0.0] * 10


def star(c, kw, mass, mt):
    zp = c.zp
    t = Track()
    if 7 <= kw <= 9:
        helium_star(t, mass, mt)
        return t
    if kw >= 10:
        t.tm = 1.0e10
        t.tscls[1] = t.tm
        t.tn = 1.0e10
        return t
    ts, lums, gb = t.tscls, t.lums, t.gb

    # MS and BGB times
    ts[1] = sse.t_bgb(mass, c.z)
    t.tm = max_(sse.thook_fraction(mass, sse.zeta(c.z)), zp[8]) * ts[1]
    # Zero- and terminal-age main-sequence luminosity
    lums[1] = sse.zams_luminosity(mass, c.z)
    lums[2] = sse.tms_luminosity(mass, c.z)
    # GB parameters
    gb[1] = powf(10.0, max_(min_(-5.7 + 0.8 * mass, -4.1 + 0.14 * mass), -4.8))
    gb[2] = 1.27e-5
    gb[8] = 8.0e-5
    gb[3] = max_(500.0 + 1.75e4 * powf(mass, 0.6), 3.0e4)
    if mass <= 2.0:
        gb[4] = zp[6]
        gb[5] = 6.0
        gb[6] = 3.0
    elif mass < 2.5:
        dx = zp[6] - (0.975 * zp[6] - 0.18 * 2.5)
        gb[4] = zp[6] - dx * (mass - 2.0) / 0.5
        gb[5] = 6.0 - (mass - 2.0) / 0.5
        gb[6] = 3.0 - (mass - 2.0) / 0.5
    else:
        gb[4] = max_(-1.0, 0.5 * zp[6] - 0.06 * mass)
        gb[4] = max_(gb[4], 0.975 * zp[6] - 0.18 * mass)
        gb[5] = 5.0
        gb[6] = 2.0
    gb[4] = powf(10.0, gb[4])
    gb[7] = powf(gb[3] / gb[4], 1.0 / (gb[5] - gb[6]))
    # Change in slope of the giant L-Mc relation
    lums[6] = gb[4] * powf(gb[7], gb[5])
    # He-ignition and BAGB luminosities
    lums[4] = c.lheif(mass, zp[2])
    lums[7] = c.lbagbf(mass, zp[2])

    if mass < 0.1 and kw <= 1:
        ts[2] = 1.1 * ts[1]
        ts[3] = 0.1 * ts[1]
        lums[3] = c.lbgbf(mass)
        t.tn = 1.0e10
        return t

    # Inverse of the GB time-luminosity relation from `start` with rate `a`.
    def dt_l(gb, a, l, low):
        if low:
            return (1.0 / ((gb[5] - 1.0) * a * gb[4])) * powf(gb[4] / l, (gb[5] - 1.0) / gb[5])
        return (1.0 / ((gb[6] - 1.0) * a * gb[3])) * powf(gb[3] / l, (gb[6] - 1.0) / gb[6])

    tgb = 0.0
    if mass <= zp[3]:
        # Base of the giant branch luminosity
        lums[3] = c.lbgbf(mass)
        # GB timescales
        ts[4] = ts[1] + dt_l(gb, gb[1], lums[3], True)
        ts[6] = ts[4] - (ts[4] - ts[1]) * powf(lums[3] / lums[6], (gb[5] - 1.0) / gb[5])
        ts[5] = ts[6] + dt_l(gb, gb[1], lums[6], False)
        # He ignition time
        if lums[4] <= lums[6]:
            ts[2] = ts[4] - dt_l(gb, gb[1], lums[4], True)
        else:
            ts[2] = ts[5] - dt_l(gb, gb[1], lums[4], False)
        tgb = ts[2] - ts[1]
        if mass <= zp[2]:
            mc1 = mcgbf(lums[4], gb, lums[6])
            lums[5] = c.lzahbf(mass, mc1, zp[2])
            ts[3] = c.thef(mass, mc1, zp[2])
        else:
            lums[5] = c.lhef(mass) * lums[4]
            ts[3] = c.thef(mass, 1.0, zp[2]) * ts[1]
    else:
        # Above Mfgb there is no GB: tscls(1) is the time of He ignition rather than the BGB.
        ts[2] = ts[1]
        ts[3] = c.thef(mass, 1.0, zp[2]) * ts[1]
        # Luminosity at the end of CHeB, i.e. the BAGB
        lums[5] = lums[7]
        # Luminosity at the end of the HG
        lums[3] = lums[4]
    # Core mass at the BGB
    if mass <= zp[2]:
        gb[9] = mcgbf(lums[3], gb, lums[6])
    elif mass <= zp[3]:
        gb[9] = c.mcheif(mass, zp[2], zp[9])
    else:
        gb[9] = c.mcheif(mass, zp[2], zp[10])
    # FAGB time parameters
    tbagb = ts[2] + ts[3]
    ts[7] = tbagb + dt_l(gb, gb[8], lums[7], True)
    ts[9] = ts[7] - (ts[7] - tbagb) * powf(lums[7] / lums[6], (gb[5] - 1.0) / gb[5])
    ts[8] = ts[9] + dt_l(gb, gb[8], lums[6], False)
    # Ltp and ttp from Mc,He at the first thermal pulse
    mcbagb = c.mcagbf(mass)
    mc1 = mcbagb
    if 0.8 <= mc1 < 2.25:
        # Second dredge-up at Ltp reduces Mc,He
        mc1 = 0.44 * mc1 + 0.448
    lums[8] = lmcgbf(mc1, gb)
    ts[13] = t_at_core_mass(mc1, gb[8], gb, ts[7], ts[8])
    # SAGB time parameters
    if mc1 <= gb[7]:
        ts[10] = ts[13] + dt_l(gb, gb[2], lums[8], True)
        ts[12] = ts[10] - (ts[10] - ts[13]) * powf(lums[8] / lums[6], (gb[5] - 1.0) / gb[5])
        ts[11] = ts[12] + dt_l(gb, gb[2], lums[6], False)
    else:
        ts[10] = ts[7]
        ts[12] = ts[9]
        ts[11] = ts[13] + dt_l(gb, gb[2], lums[8], False)
    # When Mc,C reaches Mc,C,max on the AGB
    mc2 = mcgbtf(tbagb, gb[8], gb, ts[7], ts[8], ts[9])
    mcmax = max_(max_(MCH, 0.773 * mcbagb - 0.35), 1.05 * mc2)
    if mcmax <= mc1:
        ts[14] = t_at_core_mass(mcmax, gb[8], gb, ts[7], ts[8])
    else:
        # On the SAGB: raise mcmax for any third dredge-up
        lambda_ = min_(0.3 + 0.001 * powi(mass, 5), 0.9)
        mcmax = (mcmax - lambda_ * mc1) / (1.0 - lambda_)
        ts[14] = t_at_core_mass(mcmax, gb[2], gb, ts[10], ts[11])
    ts[14] = max_(tbagb, ts[14])

    # Nuclear timescale: when Mc = Mt without further mass loss.
    if abs_(mt - mcbagb) < 1.0e-14 and kw < 5:
        tn = tbagb
    elif mt > mcbagb or (mt >= mc1 and kw > 4):
        if kw == 6:
            lambda_ = min_(0.3 + 0.001 * powi(mass, 5), 0.9)
            mc = (mt - lambda_ * mc1) / (1.0 - lambda_)
        else:
            mc = mt
        tn = t_at_core_mass(mc, gb[2], gb, ts[10], ts[11])
    elif mass > zp[3]:
        mc1 = c.mcheif(mass, zp[2], zp[10])
        if mt <= mc1:
            tn = ts[2]
        else:
            tn = ts[2] + ts[3] * ((mt - mc1) / (mcbagb - mc1))
    elif mass <= zp[2]:
        mc1 = mcgbf(lums[3], gb, lums[6])
        mc2 = mcgbf(lums[4], gb, lums[6])
        if mt <= mc1:
            tn = ts[1]
        elif mt <= mc2:
            tn = t_at_core_mass(mt, gb[1], gb, ts[4], ts[5])
        else:
            tn = ts[2] + ts[3] * ((mt - mc2) / (mcbagb - mc2))
    else:
        mc1 = c.mcheif(mass, zp[2], zp[9])
        mc2 = c.mcheif(mass, zp[2], zp[10])
        if mt <= mc1:
            tn = ts[1]
        elif mt <= mc2:
            tn = ts[1] + tgb * ((mt - mc1) / (mc2 - mc1))
        else:
            tn = ts[2] + ts[3] * ((mt - mc2) / (mcbagb - mc2))
    t.tn = min_(tn, t.tscls[14])
    return t


def helium_star(t, mass, mt):
    tm = themsf(mass)
    t.tm = tm
    t.tscls[1] = tm
    # Zero- and terminal-age helium MS luminosity
    t.lums[1] = lzhef(mass)
    am = max_(0.85 - 0.08 * mass, 0.0)
    t.lums[2] = t.lums[1] * (1.0 + 0.45 + am)
    # Helium-star GB parameters
    gb = t.gb
    gb[8] = 8.0e-5
    gb[3] = 4.1e4
    gb[4] = 5.5e4 / (1.0 + 0.4 * powi(mass, 4))
    gb[5] = 5.0
    gb[6] = 3.0
    gb[7] = powf(div(gb[3], gb[4]), 1.0 / (gb[5] - gb[6]))
    t.lums[6] = gb[4] * powf(gb[7], gb[5])
    # Helium-star GB timescales
    mc1 = mcgbf(t.lums[2], gb, t.lums[6])
    ts = t.tscls
    ts[4] = tm + div(1.0, (gb[5] - 1.0) * gb[8] * gb[4]) * powf(mc1, 1.0 - gb[5])
    ts[6] = ts[4] - (ts[4] - tm) * powf(div(gb[7], mc1), 1.0 - gb[5])
    ts[5] = ts[6] + (1.0 / ((gb[6] - 1.0) * gb[8] * gb[3])) * powf(gb[7], 1.0 - gb[6])
    # When Mc = min(Mt, Mc,C,max) on the GB
    mtc = min_(mt, 1.45 * mt - 0.31)
    if mtc <= 0.0:
        mtc = mt
    mcmax = min_(mtc, max_(MCH, 0.773 * mass - 0.35))
    ts[14] = max_(t_at_core_mass(mcmax, gb[8], gb, ts[4], ts[5]), tm)
    t.tn = ts[14]
