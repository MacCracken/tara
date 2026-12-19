"""sse/hrdiag.rs: SSE `hrdiag.f` as a stateless evaluator at constant mass, and the pieces evolv shares.

One thing differs from 1.1.0, which has it wrong (ADR 002 row 20): `helium_star` makes a star below zpars(10) a helium white
dwarf for good, where 1.1.0 does so only until the helium main sequence it never had would have ended.
"""
import rustsrc

from . import sse
from .giant import (MCH, lgbtf, lmcgbf, lpertf, lzhef, mcgbf, mcgbtf, mctmsf, rhegbf, rhehgf, rpertf, rzhef,
                    t_at_core_mass, themsf)
from .num import abs_, clamp, div, exp, ln, log10, max_, min_, powf, powi, sqrt
from .track import star

_K = {n: v for n, _, _, v, _ in rustsrc.consts("sse/hrdiag.rs")}
MLP, TINY, LUM0, KAP, AHE, ACO, NS_RADIUS = (_K[n] for n in ("MLP", "TINY", "LUM0", "KAP", "AHE", "ACO", "NS_RADIUS"))


class HrState:
    __slots__ = ("kw", "mt", "mc", "lum", "r")

    def __init__(self, kw, mt, mc, lum, r):
        self.kw, self.mt, self.mc, self.lum, self.r = kw, mt, mc, lum, r


def evolve(c, mass, age, opts):
    mt = mass
    mu = sse.thook_fraction(mass, sse.zeta(c.z))
    tm = max_(mu, c.zp[8]) * sse.t_bgb(mass, c.z)
    if age < tm or mass < 0.1:
        # Below 0.1 SSE has no post-MS model: hold the TMS state.
        return main_sequence(c, mass, min_(div(age, tm), 1.0))
    trk = star(c, 1, mass, mt)
    ts = trk.tscls

    # Events in order: the first one reached determines the path.
    ev = core_reaches_total_mass(c, trk, mass, mt)
    if ev is not None and age >= ev[0]:
        return after_core_event(c, mt, age, ev, opts)
    end_time, end_mc, end_mcbagb = agb_end(c, trk, mass, mt)
    if age >= end_time:
        return remnant(c, mass, end_mc, end_mcbagb, age - end_time, opts)

    tbagb = ts[2] + ts[3]
    if age < ts[1]:
        kw = 2
    elif age < ts[2]:
        kw = 3
    elif age < tbagb:
        kw = 4
    elif age < ts[13]:
        kw = 5
    else:
        kw = 6
    # SSE calls `star` with the current type before `hrdiag`; only the AGB types change the result (through `tn`).
    if kw >= 5:
        trk = star(c, kw, mass, mt)
    return giant(c, trk, kw, mass, mt, age, opts)


def evolve_helium_star(c, mass, age, opts):
    return helium_star(c, mass, age, opts)


def remnant_formation_time(c, trk, mass):
    mt = mass
    ev = core_reaches_total_mass(c, trk, mass, mt)
    if ev is not None:
        time, kind, fraction = ev
        if kind == "HeliumWhiteDwarf":
            return time
        if mt < c.zp[10]:
            # Becomes a helium white dwarf at once.
            return time
        he = star(c, 7, mt, mt)
        start = fraction * he.tm if kind == "EvolvedHeliumStar" else 0.0
        return time + max_(he.tscls[14] - start, 0.0)
    return agb_end(c, trk, mass, mt)[0]


def main_sequence(c, mass, tau):
    p = sse.MsPoint.new(mass, c.z, tau)
    kw = 0 if mass < c.zp[1] - 0.3 else 1
    return HrState(kw, mass, 0.0, sse.ms_luminosity_at(mass, p), sse.ms_radius_at(mass, p))


def hg_end_core_mass(c, trk, mass):
    zp = c.zp
    if mass <= zp[2]:
        return mcgbf(trk.lums[3], trk.gb, trk.lums[6])
    if mass <= zp[3]:
        return c.mcheif(mass, zp[2], zp[9])
    return c.mcheif(mass, zp[2], zp[10])


def hg_end_radius(c, trk, mass, mt):
    zp, lums = c.zp, trk.lums
    rg = c.rgbf(mt, lums[3])
    if mass <= zp[3]:
        return rg
    # He ignition and the end of the HG occur at R_min.
    rmin = c.rminf(mass)
    ry = c.ragbf(mt, lums[4], zp[2])
    rx = min_(rmin, ry)
    if mass <= MLP:
        texp = ln(mass / MLP) / ln(zp[3] / MLP)
        rx = rmin * powf(rg / rmin, texp)
    if c.tblf(mass, zp[2], zp[3]) < TINY:
        rx = ry
    return rx


def core_reaches_total_mass(c, trk, mass, mt):
    """(time, kind, helium fraction) of the first time the core mass reaches the total mass, or None."""
    zp, ts = c.zp, trk.tscls
    early = "ZeroAgeHeliumStar" if mass > zp[2] else "HeliumWhiteDwarf"

    # HG: Mc = ((1 - tau)*eta + tau)*Mc,end, increasing in tau.
    thg = ts[1] - trk.tm
    mc_end = hg_end_core_mass(c, trk, mass)
    if mc_end >= mt and thg > 0.0:
        eta = mctmsf(mass)
        tau = max_((mt / mc_end - eta) / (1.0 - eta), 0.0)
        if tau < 1.0:
            return trk.tm + tau * thg, early, 0.0
    # GB (only for M <= Mfgb, where tscls(2) > tscls(1)).
    if ts[2] > ts[1]:
        if mass <= zp[2]:
            mc_hei = mcgbf(trk.lums[4], trk.gb, trk.lums[6])
            if mc_hei >= mt:
                t = max_(t_at_core_mass(mt, trk.gb[1], trk.gb, ts[4], ts[5]), ts[1])
                if t < ts[2]:
                    return t, early, 0.0
        else:
            mcx = c.mcheif(mass, zp[2], zp[9])
            mcy = c.mcheif(mass, zp[2], zp[10])
            if mcy >= mt and mcy > mcx:
                tau = max_((mt - mcx) / (mcy - mcx), 0.0)
                if tau < 1.0:
                    return ts[1] + tau * (ts[2] - ts[1]), early, 0.0
    # CHeB: Mc = Mc,x + (Mc,BAGB - Mc,x)*tau.
    if mass <= zp[2]:
        mcx = mcgbf(trk.lums[4], trk.gb, trk.lums[6])
    else:
        mcx = c.mcheif(mass, zp[2], zp[10])
    mcbagb = c.mcagbf(mass)
    if mcbagb >= mt and mcbagb > mcx:
        tau = max_((mt - mcx) / (mcbagb - mcx), 0.0)
        if tau < 1.0:
            return ts[2] + tau * ts[3], "EvolvedHeliumStar", tau
    return None


def after_core_event(c, mt, age, ev, opts):
    time, kind, fraction = ev
    dt = age - time
    if kind == "ZeroAgeHeliumStar":
        return helium_star(c, mt, dt, opts)
    if kind == "HeliumWhiteDwarf":
        return white_dwarf(c, 10, mt, dt, opts)
    tm_he = themsf(mt)
    return helium_star(c, mt, fraction * tm_he + dt, opts)


def agb_end(c, trk, mass, mt):
    """(time, core mass, core mass at the BAGB)."""
    ts, gb = trk.tscls, trk.gb
    tbagb = ts[2] + ts[3]
    mcbagb = c.mcagbf(mass)
    mc_bagb_c = mcgbtf(tbagb, gb[8], gb, ts[7], ts[8], ts[9])
    mcmax = max_(max_(MCH, 0.773 * mcbagb - 0.35), 1.05 * mc_bagb_c)
    # Early AGB: the CO core reaches Mc,max before the first thermal pulse.
    t_eagb = t_at_core_mass(mcmax, gb[8], gb, ts[7], ts[8])
    if t_eagb < ts[13]:
        return max_(t_eagb, tbagb), mcmax, mcbagb
    # TP-AGB: the dredge-up-limited core reaches min(Mt, Mc,max).
    lambda_ = min_(0.3 + 0.001 * powi(mass, 5), 0.9)
    mc_tp = mcgbtf(ts[13], gb[2], gb, ts[10], ts[11], ts[12])
    target = min_(mt, mcmax)
    raw = (target - lambda_ * mc_tp) / (1.0 - lambda_)
    t_tp = max_(t_at_core_mass(raw, gb[2], gb, ts[10], ts[11]), ts[13])
    return t_tp, target, mcbagb


def giant(c, trk, kw, mass, mt, aj, opts):
    zp, ts, lums, gb = c.zp, trk.tscls, trk.lums, trk.gb
    mcx_out = 0.0
    if kw == 2:
        thg = ts[1] - trk.tm
        rtms = sse.tms_radius(mass, c.z)
        tau = (aj - trk.tm) / thg
        mc = ((1.0 - tau) * mctmsf(mass) + tau) * hg_end_core_mass(c, trk, mass)
        lum = lums[2] * powf(lums[3] / lums[2], tau)
        rx = hg_end_radius(c, trk, mass, mt)
        r = rtms * powf(rx / rtms, tau)
    elif kw == 3:
        lum = lgbtf(aj, gb[1], gb, ts[4], ts[5], ts[6])
        if mass <= zp[2]:
            # Degenerate He core growing on the GB
            mc = mcgbf(lum, gb, lums[6])
        else:
            # Non-degenerate core growing only slightly
            tau = (aj - ts[1]) / (ts[2] - ts[1])
            mcx = c.mcheif(mass, zp[2], zp[9])
            mcy = c.mcheif(mass, zp[2], zp[10])
            mc = mcx + (mcy - mcx) * tau
        r = c.rgbf(mt, lum)
    elif kw == 4:
        lum, r, mc = core_helium_burning(c, trk, mass, mt, aj)
    else:
        # AGB: the He core stays constant until the CO core catches it at Ltp.
        mcbagb = c.mcagbf(mass)
        if kw == 5:
            mcx = mcgbtf(aj, gb[8], gb, ts[7], ts[8], ts[9])
            lum = lmcgbf(mcx, gb)
            r, mc, mcx_out = c.ragbf(mt, lum, zp[2]), mcbagb, mcx
        else:
            mc_raw = mcgbtf(aj, gb[2], gb, ts[10], ts[11], ts[12])
            lum = lmcgbf(mc_raw, gb)
            # Approximate third dredge-up by limiting Mc.
            lambda_ = min_(0.3 + 0.001 * powi(mass, 5), 0.9)
            mc_tp = mcgbtf(ts[13], gb[2], gb, ts[10], ts[11], ts[12])
            mc = mc_raw - lambda_ * (mc_raw - mc_tp)
            r, mcx_out = c.ragbf(mt, lum, zp[2]), mc

    # Core luminosity and radius, then perturb L and R for a small envelope.
    lx, rx = core_luminosity_radius(c, trk, kw, mass, mc, mcx_out, aj, opts)
    mew = ((mt - mc) / mt) * clamp(powf(lum / LUM0, KAP), 1.2, 5.0)
    lum, r = perturb(mt, mew, lum, r, lx, rx)
    return HrState(kw, mt, mc, lum, r)


def core_luminosity_radius(c, trk, kw, mass, mc, mcx, aj, opts):
    zp, ts = c.zp, trk.tscls
    tbagb = ts[2] + ts[3]
    if kw in (2, 3):
        if mass > zp[2]:
            return lzhef(mc), rzhef(mc)
        return wd_luminosity_at_birth(c, mc, AHE, opts), wd_radius(mc)
    if kw == 4:
        tau = (aj - ts[2]) / ts[3]
        he = star(c, 7, mc, mc)
        am = max_(0.85 - 0.08 * mc, 0.0)
        lx = he.lums[1] * (1.0 + 0.45 * tau + am * tau * tau)
        am = max_(0.4 - 0.22 * log10(mc), 0.0)
        return lx, rzhef(mc) * (1.0 + am * (tau - powi(tau, 6)))
    if kw == 5:
        tau = 3.0 * (aj - tbagb) / (trk.tn - tbagb) if trk.tn > tbagb else 0.0
        he = star(c, 9, mc, mc)
        lx = lmcgbf(mcx, he.gb)
        if tau < 1.0:
            lx = he.lums[2] * powf(lx / he.lums[2], tau)
        rx = min_(rhehgf(mc, lx, rzhef(mc), he.lums[2]), rhegbf(lx))
        return lx, rx
    return wd_luminosity_at_birth(c, mc, ACO, opts), wd_radius(mc)


def core_helium_burning(c, trk, mass, mt, aj):
    zp, ts, lums = c.zp, trk.tscls, trk.lums
    if mass <= zp[2]:
        mcx = mcgbf(lums[4], trk.gb, lums[6])
    else:
        mcx = c.mcheif(mass, zp[2], zp[10])
    tau = (aj - ts[2]) / ts[3]
    mc = mcx + (c.mcagbf(mass) - mcx) * tau

    def cube_root(x): return powf(x, 1.0 / 3.0)

    if mass <= zp[2]:
        lx = lums[5]
        ly = lums[7]
        rx = c.rzahbf(mt, mc, zp[2])
        rg = c.rgbf(mt, lx)
        rmin = rg * powf(zp[13], mass / zp[2])
        texp = clamp(rmin / rx, 0.4, 2.5)
        ry = c.ragbf(mt, ly, zp[2])
        if rmin < rx:
            taul = cube_root(ln(rx / rmin))
        else:
            rmin = rx
            taul = 0.0
        tauh = cube_root(ln(ry / rmin))
        tau2 = taul * (tau - 1.0) + tauh * tau
        lum = lx * powf(ly / lx, powf(tau, texp))
        r = rmin * exp(powi(abs_(tau2), 3))
    elif mass > zp[3]:
        # HM stars: a blue phase before tloop, then a red-giant phase.
        tbl = c.tblf(mass, zp[2], zp[3])
        tloop = ts[2] + tbl * ts[3]
        rg = c.rgbf(mt, lums[4])
        rx = c.ragbf(mt, lums[4], zp[2])
        rmin = min_(c.rminf(mass), rx)
        if mass <= MLP:
            texp = ln(mass / MLP) / ln(zp[3] / MLP)
            rx = rmin * powf(rg / rmin, texp)
        else:
            rx = rmin
        texp = clamp(rmin / rx, 0.4, 2.5)
        lum = lums[4] * powf(lums[7] / lums[4], powf(tau, texp))
        if aj < tloop:
            ly = lums[4] * powf(lums[7] / lums[4], powf(tbl, texp))
            ry = c.ragbf(mt, ly, zp[2])
            taul = cube_root(ln(rx / rmin)) if abs_(rmin - rx) > TINY else 0.0
            tauh = cube_root(ln(ry / rmin)) if ry > rmin else 0.0
            tau = (aj - ts[2]) / (tbl * ts[3])
            tau2 = taul * (tau - 1.0) + tauh * tau
            r = rmin * exp(powi(abs_(tau2), 3))
        else:
            r = c.ragbf(mt, lum, zp[2])
    else:
        # IM stars: a red-giant phase before tloop, then a blue loop.
        tau2 = 1.0 - c.tblf(mass, zp[2], zp[3])
        tloop = ts[2] + tau2 * ts[3]
        if aj < tloop:
            tau = (tloop - aj) / (tau2 * ts[3])
            lum = lums[5] * powf(lums[4] / lums[5], powi(tau, 3))
            r = c.rgbf(mt, lum)
        else:
            lx = lums[5]
            ly = lums[7]
            rx = c.rgbf(mt, lx)
            rmin = c.rminf(mt)
            texp = clamp(rmin / rx, 0.4, 2.5)
            ry = c.ragbf(mt, ly, zp[2])
            if rmin < rx:
                taul = cube_root(ln(rx / rmin))
            else:
                rmin = rx
                taul = 0.0
            tauh = cube_root(ln(ry / rmin))
            tau = (aj - tloop) / (ts[3] - (tloop - ts[2]))
            tau2 = taul * (tau - 1.0) + tauh * tau
            lum = lx * powf(ly / lx, powf(tau, texp))
            r = rmin * exp(powi(abs_(tau2), 3))
    return lum, r, mc


def helium_star(c, mass, aj, opts):
    mt = mass
    if mt < c.zp[10]:
        # SSE turns light helium stars straight into He white dwarfs, and they stay so (ADR 002 row 20).
        return white_dwarf(c, 10, mt, aj, opts)
    trk = star(c, 7, mass, mt)
    if aj < trk.tm:
        # Helium main sequence
        tau = aj / trk.tm
        am = max_(0.85 - 0.08 * mass, 0.0)
        lum = trk.lums[1] * (1.0 + 0.45 * tau + am * tau * tau)
        am = max_(0.4 - 0.22 * log10(mt), 0.0)
        r = rzhef(mt) * (1.0 + am * (tau - powi(tau, 6)))
        return HrState(7, mt, 0.0, lum, r)
    ts = trk.tscls
    if aj >= ts[14]:
        # Core has reached Mc,max: remnant.
        mtc = helium_mtc(mt)
        mcmax = min_(mtc, max_(MCH, 0.773 * mass - 0.35))
        return helium_remnant(c, mass, mcmax, aj - ts[14], opts)
    # Helium shell burning (HG, then GB once R reaches the GB radius).
    gb = trk.gb
    lum = lgbtf(aj, gb[8], gb, ts[4], ts[5], ts[6])
    r = rhehgf(mt, lum, rzhef(mt), trk.lums[2])
    rg = rhegbf(lum)
    kw = 8
    if r >= rg:
        kw = 9
        r = rg
    mc = mcgbf(lum, gb, trk.lums[6])
    mtc = helium_mtc(mt)
    lx = wd_luminosity_at_birth(c, mc, ACO, opts)
    rx = wd_radius(mc)
    mew = ((mtc - mc) / mtc) * 5.0
    lum, r = perturb(mt, mew, lum, r, lx, rx)
    return HrState(kw, mt, mc, lum, r)


def helium_mtc(mt):
    return min_(mt, 1.45 * mt - 0.31)


def helium_remnant(c, mass, mc, age, opts):
    if mc < MCH:
        if mass < 1.6:
            return white_dwarf(c, 11, max_(mc, (mc + 0.31) / 1.45), age, opts)
        return white_dwarf(c, 12, mc, age, opts)
    if mass < 1.6:
        return massless_remnant()
    return compact_object(mc, mass, age, opts)


def remnant(c, mass, mc, mcbagb, age, opts):
    if mc < MCH:
        if opts.white_dwarf_mass == "Hpe1995":
            mc = hpe1995_white_dwarf_mass(c, mass)
        kw = 11 if mcbagb < 1.6 else 12
        return white_dwarf(c, kw, mc, age, opts)
    if mcbagb < 1.6:
        # Not massive enough to ignite carbon: no remnant after the SN.
        return massless_remnant()
    return compact_object(mc, mass, age, opts)


def hpe1995_white_dwarf_mass(c, mass):
    if c.zp[14] >= 1.0e-8:
        mc = min_(0.36 + 0.104 * mass, 0.58 + 0.061 * mass)
        mc = max_(0.54 + 0.042 * mass, mc)
        mc = 0.46 if mass < 1.0 else mc
    else:
        mc = min_(0.29 + 0.178 * mass, 0.65 + 0.062 * mass)
        mc = max_(0.54 + 0.073 * mass, mc)
    return min_(mc, MCH)


def compact_object(mc, mt, age, opts):
    m_rem = compact_remnant_mass(mc, mt, opts)
    if m_rem <= opts.max_neutron_star_mass:
        return HrState(13, m_rem, m_rem, neutron_star_luminosity(m_rem, age), NS_RADIUS)
    return HrState(14, m_rem, m_rem, 1.0e-10, 4.24e-6 * m_rem)


def neutron_star_luminosity(mt, age):
    return 0.02 * powf(mt, 0.67) / powi(max_(age, 0.1), 2)


def compact_remnant_mass(mc, mt, opts):
    if opts.ns_bh_mass == "Hurley2000":
        return 1.17 + 0.09 * mc
    if mc < 2.5:
        mcx = 0.161767 * mc + 1.067055
    else:
        mcx = 0.314154 * mc + 0.686088
    if mc <= 5.0:
        return mcx
    if mc < 7.6:
        return mcx + (mc - 5.0) * (mt - mcx) / 2.6
    return mt


def massless_remnant():
    return HrState(15, 0.0, 0.0, 1.0e-10, 1.0e-10)


def white_dwarf(c, kw, mt, age, opts):
    xx = AHE if kw == 10 else ACO
    if opts.white_dwarf_cooling == "Mestel":
        lum = 635.0 * mt * c.zp[14] / powf(xx * (age + 0.1), 1.4)
    elif age < 9000.0:
        lum = 300.0 * mt * c.zp[14] / powf(xx * (age + 0.1), 1.18)
    else:
        fac = powf(9000.1 * xx, 5.3)
        lum = 300.0 * fac * mt * c.zp[14] / powf(xx * (age + 0.1), 6.48)
    r = wd_radius(mt)
    if mt < 0.0005:
        r = 0.09
    if mt < 0.000005:
        r = 0.009
    return HrState(kw, mt, mt, lum, r)


def wd_radius(mt):
    r = 0.0115 * sqrt(max_(1.48204e-6, powf(MCH / mt, 2.0 / 3.0) - powf(mt / MCH, 2.0 / 3.0)))
    return min_(r, 0.1)


def wd_luminosity_at_birth(c, mc, xx, opts):
    if opts.white_dwarf_cooling == "Mestel":
        return 635.0 * mc * c.zp[14] / powf(xx * 0.1, 1.4)
    return 300.0 * mc * c.zp[14] / powf(xx * 0.1, 1.18)


def perturb(mt, mew, lum, r, lx, rx):
    if mew >= 1.0:
        return lum, r
    lum = lx * powf(lum / lx, lpertf(mt, mew))
    xx = 0.0 if r <= rx else rpertf(mt, mew, r, rx)
    return lum, rx * powf(r / rx, xx)
