"""sse/evolv.rs: the time-stepped integrator with winds — `evolv1.f`, `mlwind.f`, `deltat.f` and a stateful `hrdiag.f`."""
import rustsrc

from . import sse
from .giant import MCH, lgbtf, lmcgbf, mcgbf, mcgbtf, mctmsf, rhegbf, rhehgf, rzhef, t_at_core_mass
from .hrdiag import (HrState, KAP, LUM0, NS_RADIUS, TINY, compact_remnant_mass, core_helium_burning,
                     core_luminosity_radius, helium_mtc, hg_end_core_mass, hg_end_radius, hpe1995_white_dwarf_mass,
                     neutron_star_luminosity, perturb, white_dwarf)
from .num import abs_, clamp, log10, max_, min_, powf, powi, sqrt
from .track import star

_K = {n: v for n, _, _, v, _ in rustsrc.consts("sse/evolv.rs")}
MAX_STEPS, PTS1, PTS2, PTS3, TOL, EPS, ALPHA2 = (_K[n] for n in ("MAX_STEPS", "PTS1", "PTS2", "PTS3", "TOL", "EPS",
                                                               "ALPHA2"))


def mlwind(kw, lum, r, mt, mc, z, neta, hewind):
    dms = 0.0
    if lum > 4000.0:
        x = min_((lum - 4000.0) / 500.0, 1.0)
        dms = 9.6e-15 * x * powf(r, 0.81) * powf(lum, 1.24) * powf(mt, 0.16)
        dms *= sqrt(z / 0.02)
    if 2 <= kw <= 9:
        # Reimers; the binary enhancement term vanishes for a single star.
        dml = neta * 4.0e-13 * r * lum / mt
        if kw == 5 or kw == 6:
            p0 = min_(powf(10.0, -2.07 - 0.9 * log10(mt) + 1.94 * log10(r)), 2000.0)
            dmt = powf(10.0, -11.4 + 0.0125 * (p0 - 100.0 * max_(mt - 2.5, 0.0)))
            dml = max_(dml, min_(dmt, 1.36e-9 * lum))
        if kw > 6:
            dms = max_(dml, 1.0e-13 * hewind * powf(lum, 1.5))
        else:
            dms = max_(dml, dms)
            mew = ((mt - mc) / mt) * clamp(powf(lum / LUM0, KAP), 1.2, 5.0)
            if mew < 1.0:
                dms = max_(dms, 1.0e-13 * powf(lum, 1.5) * (1.0 - mew))
            x = 1.0e-5 * r * sqrt(lum)
            if lum > 6.0e5 and x > 1.0:
                dms += 0.1 * powi(x - 1.0, 3) * (lum / 6.0e5 - 1.0)
    return dms


def deltat(kw, age, tm, tn, ts, dt_prev):
    if kw in (0, 1):
        return PTS1 * tm, tm - age
    if kw == 2:
        return PTS1 * (ts[1] - tm), ts[1] - age
    if kw == 3:
        dt = PTS2 * (ts[4] - age) if age < ts[6] else PTS2 * (ts[5] - age)
        return dt, min_(ts[2], tn) - age
    if kw == 4:
        return PTS2 * ts[3], min_(tn, ts[2] + ts[3]) - age
    if kw == 5:
        dt = PTS3 * (ts[7] - age) if age < ts[9] else PTS3 * (ts[8] - age)
        return dt, min_(tn, ts[13]) - age
    if kw == 6:
        dt = PTS3 * (ts[10] - age) if age < ts[12] else PTS3 * (ts[11] - age)
        return min_(dt, 0.005), tn - age
    if kw == 7:
        return PTS1 * tm, tm - age
    if kw in (8, 9):
        dt = PTS2 * (ts[4] - age) if age < ts[6] else PTS2 * (ts[5] - age)
        return dt, tn - age
    dt = clamp(dt_prev * 10.0, 0.1, 500.0)
    return dt, dt


class Vars:
    """What SSE `hrdiag` receives by reference and may change."""

    __slots__ = ("mass", "aj", "mt", "kw", "trk", "trk_key")

    def set_track(self, c, kw):
        """`trk = star(kw, mass, mt)`, skipped when `trk` already holds exactly these arguments."""
        key = (kw, self.mass, self.mt)          # equal floats are equal bits here: a mass is never -0.0 or NaN
        if self.trk_key != key:
            self.trk = star(c, kw, self.mass, self.mt)
            self.trk_key = key


def hrdiag(c, v, mc_in, opts):
    """One call of SSE `hrdiag`: updates `v` as the Fortran does and returns (r, lum, mc)."""
    zp = c.zp
    mc = mc_in
    lum = 0.0
    r = 0.0
    mcx_core = 0.0
    mtc = 0.0

    if v.kw <= 6:
        ts = v.trk.tscls
        tm = v.trk.tm
        tbagb = ts[2] + ts[3]
        thg = ts[1] - tm
        if v.aj < ts[1]:
            if v.aj < tm:
                # Main sequence
                mc = 0.0
                p = sse.MsPoint.new(v.mass, c.z, v.aj / tm)
                lum = sse.ms_luminosity_at(v.mass, p)
                r = sse.ms_radius_at(v.mass, p)
                v.kw = 0 if v.mass < zp[1] - 0.3 else 1
            else:
                # Hertzsprung gap
                mcx = mc
                tau = (v.aj - tm) / thg
                mc = ((1.0 - tau) * mctmsf(v.mass) + tau) * hg_end_core_mass(c, v.trk, v.mass)
                mc = max_(mc, mcx)
                if mc >= v.mt:
                    mc = core_exhausts_envelope(c, v)
                else:
                    lums = v.trk.lums
                    lum = lums[2] * powf(lums[3] / lums[2], tau)
                    rtms = sse.tms_radius(v.mass, c.z)
                    rx = hg_end_radius(c, v.trk, v.mass, v.mt)
                    r = rtms * powf(rx / rtms, tau)
                    v.kw = 2
        elif v.aj < ts[2]:
            # First giant branch
            v.kw = 3
            gb = v.trk.gb
            lum = lgbtf(v.aj, gb[1], gb, ts[4], ts[5], ts[6])
            if v.mass <= zp[2]:
                mc = mcgbf(lum, gb, v.trk.lums[6])
            else:
                tau = (v.aj - ts[1]) / (ts[2] - ts[1])
                mcx = c.mcheif(v.mass, zp[2], zp[9])
                mcy = c.mcheif(v.mass, zp[2], zp[10])
                mc = mcx + (mcy - mcx) * tau
            r = c.rgbf(v.mt, lum)
            if mc >= v.mt:
                mc = core_exhausts_envelope(c, v)
        elif v.aj < tbagb:
            # Core helium burning
            if v.kw == 3 and v.mass <= zp[2]:
                v.mass = v.mt
                v.set_track(c, v.kw)
                v.aj = v.trk.tscls[2]
            lum, r, mc = core_helium_burning(c, v.trk, v.mass, v.mt, v.aj)
            if mc >= v.mt:
                # Evolved MS naked helium star
                v.kw = 7
                xx = (v.aj - v.trk.tscls[2]) / v.trk.tscls[3]
                v.mass = v.mt
                v.set_track(c, 7)
                v.aj = xx * v.trk.tm
            else:
                v.kw = 4
        else:
            # Asymptotic giant branch
            gb = v.trk.gb
            mcbagb = c.mcagbf(v.mass)
            mcx = mcgbtf(tbagb, gb[8], gb, ts[7], ts[8], ts[9])
            mcmax = max_(max_(MCH, 0.773 * mcbagb - 0.35), 1.05 * mcx)
            naked = False
            if v.aj < ts[13]:
                mcx = mcgbtf(v.aj, gb[8], gb, ts[7], ts[8], ts[9])
                mc = mcbagb
                lum = lmcgbf(mcx, gb)
                if v.mt <= mc:
                    # Envelope lost before the interior has finished burning: post-HeMS naked helium star.
                    v.kw = 9
                    v.mt = mc
                    v.mass = v.mt
                    mc = mcx
                    v.set_track(c, 9)
                    he = v.trk
                    v.aj = max_(t_at_core_mass(mc, he.gb[8], he.gb, he.tscls[4], he.tscls[5]), he.tm)
                    naked = True
                else:
                    v.kw = 5
            else:
                v.kw = 6
                mc = mcgbtf(v.aj, gb[2], gb, ts[10], ts[11], ts[12])
                lum = lmcgbf(mc, gb)
                # Approximate third dredge-up by limiting Mc.
                lambda_ = min_(0.3 + 0.001 * powi(v.mass, 5), 0.9)
                mc_tp = mcgbtf(ts[13], gb[2], gb, ts[10], ts[11], ts[12])
                mc -= lambda_ * (mc - mc_tp)
                mcx = mc
                mcmax = min_(v.mt, mcmax)
            if not naked:
                r = c.ragbf(v.mt, lum, zp[2])
                mcx_core = mcx
                if mcmax - mcx < TINY:
                    v.aj = 0.0
                    mc = mcmax
                    if mc < MCH:
                        if opts.white_dwarf_mass == "Hpe1995":
                            mc = hpe1995_white_dwarf_mass(c, v.mass)
                        v.mt = mc
                        v.kw = 11 if mcbagb < 1.6 else 12
                        v.mass = v.mt
                    elif mcbagb < 1.6:
                        # No carbon ignition: no remnant after the SN.
                        v.kw = 15
                        v.mt = 0.0
                        lum = 1.0e-10
                        r = 1.0e-10
                    else:
                        v.mt = compact_remnant_mass(mc, v.mt, opts)
                        mc = v.mt
                        v.kw = 13 if v.mt <= opts.max_neutron_star_mass else 14

    if 7 <= v.kw <= 9:
        # Naked helium star
        rx = rzhef(v.mt)
        if v.aj < v.trk.tm:
            v.kw = 7
            tau = v.aj / v.trk.tm
            am = max_(0.85 - 0.08 * v.mass, 0.0)
            lum = v.trk.lums[1] * (1.0 + 0.45 * tau + am * tau * tau)
            am = max_(0.4 - 0.22 * log10(v.mt), 0.0)
            r = rx * (1.0 + am * (tau - powi(tau, 6)))
            mc = 0.0
            if v.mt < zp[10]:
                v.kw = 10
        else:
            # Helium shell burning
            v.kw = 8
            gb = v.trk.gb
            ts = v.trk.tscls
            lum = lgbtf(v.aj, gb[8], gb, ts[4], ts[5], ts[6])
            r = rhehgf(v.mt, lum, rx, v.trk.lums[2])
            rg = rhegbf(lum)
            if r >= rg:
                v.kw = 9
                r = rg
            mc = mcgbf(lum, gb, v.trk.lums[6])
            mtc = helium_mtc(v.mt)
            mcmax = min_(mtc, max_(MCH, 0.773 * v.mass - 0.35))
            if mcmax - mc < TINY:
                v.aj = 0.0
                mc = mcmax
                if mc < MCH:
                    if v.mass < 1.6:
                        v.mt = max_(mc, (mc + 0.31) / 1.45)
                        v.kw = 11
                    else:
                        v.mt = mc
                        v.kw = 12
                    v.mass = v.mt
                elif v.mass < 1.6:
                    v.kw = 15
                    v.mt = 0.0
                    lum = 1.0e-10
                    r = 1.0e-10
                else:
                    v.mt = compact_remnant_mass(mc, v.mt, opts)
                    mc = v.mt
                    v.kw = 13 if v.mt <= opts.max_neutron_star_mass else 14

    if 10 <= v.kw <= 12:
        mc = v.mt
        if mc >= MCH:
            # Accretion-induced collapse (not reached without accretion).
            v.aj = 0.0
            if v.kw == 12:
                v.kw = 13
                v.mt = 1.3
            else:
                v.kw = 15
                v.mt = 0.0
                lum = 1.0e-10
                r = 1.0e-10
        else:
            wd = white_dwarf(c, v.kw, v.mt, v.aj, opts)
            lum = wd.lum
            r = wd.r
    if v.kw == 13:
        mc = v.mt
        if mc > opts.max_neutron_star_mass:
            v.kw = 14
            v.aj = 0.0
        else:
            lum = neutron_star_luminosity(v.mt, v.aj)
            r = NS_RADIUS
    if v.kw == 14:
        mc = v.mt
        lum = 1.0e-10
        r = 4.24e-6 * v.mt

    # Core L and R, then perturb L and R for a small envelope.
    if 2 <= v.kw <= 9 and v.kw != 7:
        lx, rx = core_luminosity_radius(c, v.trk, v.kw, v.mass, mc, mcx_core, v.aj, opts)
        if v.kw == 4 or v.kw == 5:
            # SSE re-calls `star` with the current type after using the core star's parameters.
            v.set_track(c, v.kw)
        if v.kw >= 8:
            mew = ((mtc - mc) / mtc) * 5.0
        else:
            mew = ((v.mt - mc) / v.mt) * clamp(powf(lum / LUM0, KAP), 1.2, 5.0)
        lum, r = perturb(v.mt, mew, lum, r, lx, rx)
    return r, lum, mc


def core_exhausts_envelope(c, v):
    """Updates `v` and returns the new core mass."""
    v.aj = 0.0
    if v.mass > c.zp[2]:
        mc = 0.0
        v.mass = v.mt
        v.kw = 7
        v.set_track(c, 7)
    else:
        mc = v.mt
        v.mass = v.mt
        v.kw = 10
    return mc


def evolve(c, kw0, mass0, ages_myr, opts, steps=None, notes=None):
    """SSE `evolv1` for a single star: the state at each age. `steps`, a list, receives one tuple per step (tphys, dtm, kw,
    mass, mt, mc, lum, r, aj, epoch, radius-control iterations), the trajectory class T compares; `notes`, a list, the
    warnings."""
    out = []
    if not ages_myr:
        return out
    first = ages_myr[0]
    neta = opts.reimers_eta
    hewind = opts.helium_wind

    v = Vars()
    v.mass, v.aj, v.mt, v.kw, v.trk_key = mass0, 0.0, mass0, kw0, None
    v.set_track(c, kw0)
    r = lum = mc = 0.0
    epoch = tphys = dtm = 0.0
    ajhold = 0.0
    target = 0
    tsave = first
    it = 0

    def state(v, r, lum, mc): return HrState(v.kw, v.mt, mc, lum, r)

    for j in range(1, MAX_STEPS + 1):
        # Mass lost over the previous step.
        dms = 0.0
        if neta > TINY and j > 1:
            dms = mlwind(v.kw, lum, r, v.mt, mc, c.z, neta, hewind) * 1.0e6 * dtm
            if v.kw < 10:
                dml = v.mt - mc
                if dml < dms:
                    dtm *= dml / dms
                    dms = dml
        # Limit to 1% mass loss.
        if dms > 0.01 * v.mt:
            dtm = 0.01 * v.mt * dtm / dms
            dms = 0.01 * v.mt
        # Update the mass and reset the epoch of a MS (or HG) star.
        if dms > 0.0:
            v.mt -= dms
            if v.kw <= 2 or v.kw == 7:
                m0 = v.mass
                mc1 = mc
                v.mass = v.mt
                tmold = v.trk.tm
                tbgold = v.trk.tscls[1]
                v.set_track(c, v.kw)
                if v.kw == 2:
                    if v.trk.gb[9] < mc1 or m0 > c.zp[3]:
                        v.mass = m0
                    else:
                        t = v.trk.tm + (v.trk.tscls[1] - v.trk.tm) * (ajhold - tmold) / (tbgold - tmold)
                        epoch = tphys - t
                else:
                    epoch = tphys - ajhold * v.trk.tm / tmold
        tphys += dtm
        v.aj = tphys - epoch
        v.set_track(c, v.kw)
        kwold = v.kw
        r, lum, mc = hrdiag(c, v, mc, opts)

        if steps is not None:
            steps.append((tphys, dtm, v.kw, v.mass, v.mt, mc, lum, r, v.aj, epoch, it))
        if v.kw == 15 and (j == 1 or v.kw != kwold):
            # Massless remnant: SSE stops here.
            break
        epoch = tphys - v.aj
        while tphys >= tsave:
            out.append(state(v, r, lum, mc))
            target += 1
            if target == len(ages_myr):
                return out
            tsave = ages_myr[target]

        # Choose the next step.
        rm0 = r
        ajhold = v.aj
        kwold = v.kw
        dt, dtr = deltat(v.kw, v.aj, v.trk.tm, v.trk.tn, v.trk.tscls, dtm)
        dtm = dt
        m0 = v.mass
        it = 0
        # Trial `hrdiag` calls below share `v` with the run, exactly as the Fortran shares its by-reference arguments.
        limit_radius = True
        if dtr - dtm <= TOL and v.kw <= 9:
            # Type change ahead: check the radius jump at the boundary.
            v.aj = max_(v.aj, v.aj * (1.0 - EPS) + dtr)
            r1, _, _ = hrdiag(c, v, mc, opts)
            dr = r1 - rm0
            if abs_(dr) > 0.1 * rm0:
                dtm = dtr - ajhold * EPS
                dtm = ALPHA2 * max_(r1, rm0) * dtm / abs_(dr)
            else:
                dtm = dtr
                limit_radius = False
        # Limit the radius change to 10% (assuming no further mass loss).
        if limit_radius:
            while True:
                v.aj = ajhold + dtm
                r1, _, _ = hrdiag(c, v, mc, opts)
                dr = r1 - rm0
                it += 1
                if it == 20 and v.kw == 4:
                    break
                if it > 30:
                    if notes is not None:
                        notes.append(("sse: time-step radius control did not converge", v.kw, v.mass))
                    break
                if abs_(dr) > 0.1 * rm0:
                    dtm = ALPHA2 * max_(rm0, r1) * dtm / abs_(dr)
                    if it >= 20:
                        dtm *= 0.5
                else:
                    break
        # Undo a type change made by the trial calls.
        if v.kw != kwold:
            v.kw = kwold
            v.mass = m0
            v.set_track(c, v.kw)
        dtm = min_(max_(dtm, 1.0e-7 * v.aj), tsave - tphys)
    # Massless remnant or step limit: report the final state for the rest.
    if len(out) < len(ages_myr) and v.kw != 15 and notes is not None:
        notes.append(("sse: evolution stopped at the step limit", v.kw, mass0))
    last = state(v, r, lum, mc)
    return out + [last] * (len(ages_myr) - len(out))
