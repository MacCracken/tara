//! Time-stepped SSE evolution with stellar winds: ports of `evolv1.f`,
//! `mlwind.f`, `deltat.f` and a stateful `hrdiag.f`.
//!
//! `hrdiag` here is the literal per-step routine: like the Fortran it reads
//! and updates the stellar type, age and masses (Fortran passes them by
//! reference), so the driver can reproduce SSE's step-by-step behaviour,
//! including the trial calls of its time-step control. Spin, magnetic
//! braking, natal kicks and the convective envelope (`mrenv`) are omitted:
//! they do not affect L, R or the masses of a single star.

use super::giant::{
    GbCoeffs, MCH, lgbtf, lmcgbf, mcgbf, mcgbtf, mctmsf, rhegbf, rhehgf, rzhef, t_at_core_mass,
};
use super::hrdiag::{
    HrState, KAP, LUM0, NS_RADIUS, TINY, compact_remnant_mass, core_helium_burning,
    core_luminosity_radius, helium_mtc, hg_end_core_mass, hg_end_radius, hpe1995_white_dwarf_mass,
    neutron_star_luminosity, perturb, white_dwarf,
};
use super::track::{Track, star};
use super::{SseOptions, WhiteDwarfMass};

/// Maximum number of steps per run (SSE `nv`).
const MAX_STEPS: usize = 50_000;
/// Time-step fractions of each phase (SSE `pts1`–`pts3`).
const PTS1: f64 = 0.05;
const PTS2: f64 = 0.01;
const PTS3: f64 = 0.02;
/// SSE `evolv1` tolerances.
const TOL: f64 = 1.0e-10;
const EPS: f64 = 1.0e-6;
const ALPHA2: f64 = 0.09;

/// Wind mass-loss rate in M☉/yr (SSE `mlwind`) for a single star.
///
/// Nieuwenhuijzen & de Jager (1990) for L > 4000 L☉; Reimers (η·4×10⁻¹³
/// R L / M) from the HG onwards; Vassiliadis & Wood (1993) on the AGB;
/// helium-star winds (`hewind`·10⁻¹³ L^1.5); reduced Wolf-Rayet-like winds
/// for a small hydrogen envelope; LBV-like mass loss beyond the
/// Humphreys–Davidson limit.
#[allow(clippy::too_many_arguments)]
fn mlwind(kw: u8, lum: f64, r: f64, mt: f64, mc: f64, z: f64, neta: f64, hewind: f64) -> f64 {
    let mut dms = 0.0;
    if lum > 4000.0 {
        let x = ((lum - 4000.0) / 500.0).min(1.0);
        dms = 9.6e-15 * x * r.powf(0.81) * lum.powf(1.24) * mt.powf(0.16);
        dms *= (z / 0.02).sqrt();
    }
    if (2..=9).contains(&kw) {
        // Reimers; the binary enhancement term vanishes for a single star.
        let mut dml = neta * 4.0e-13 * r * lum / mt;
        if kw == 5 || kw == 6 {
            let p0 = 10.0_f64
                .powf(-2.07 - 0.9 * mt.log10() + 1.94 * r.log10())
                .min(2000.0);
            let dmt = 10.0_f64.powf(-11.4 + 0.0125 * (p0 - 100.0 * (mt - 2.5).max(0.0)));
            dml = dml.max(dmt.min(1.36e-9 * lum));
        }
        if kw > 6 {
            dms = dml.max(1.0e-13 * hewind * lum.powf(1.5));
        } else {
            dms = dml.max(dms);
            let mew = ((mt - mc) / mt) * (lum / LUM0).powf(KAP).clamp(1.2, 5.0);
            if mew < 1.0 {
                dms = dms.max(1.0e-13 * lum.powf(1.5) * (1.0 - mew));
            }
            let x = 1.0e-5 * r * lum.sqrt();
            if lum > 6.0e5 && x > 1.0 {
                dms += 0.1 * (x - 1.0).powi(3) * (lum / 6.0e5 - 1.0);
            }
        }
    }
    dms
}

/// Base time step `(dt, dtr)` in Myr for the current type (SSE `deltat`).
/// `dt_prev` is the previous step, used for remnants.
fn deltat(kw: u8, age: f64, tm: f64, tn: f64, ts: &[f64; 15], dt_prev: f64) -> (f64, f64) {
    match kw {
        0 | 1 => (PTS1 * tm, tm - age),
        2 => (PTS1 * (ts[1] - tm), ts[1] - age),
        3 => {
            let dt = if age < ts[6] {
                PTS2 * (ts[4] - age)
            } else {
                PTS2 * (ts[5] - age)
            };
            (dt, ts[2].min(tn) - age)
        }
        4 => (PTS2 * ts[3], tn.min(ts[2] + ts[3]) - age),
        5 => {
            let dt = if age < ts[9] {
                PTS3 * (ts[7] - age)
            } else {
                PTS3 * (ts[8] - age)
            };
            (dt, tn.min(ts[13]) - age)
        }
        6 => {
            let dt = if age < ts[12] {
                PTS3 * (ts[10] - age)
            } else {
                PTS3 * (ts[11] - age)
            };
            (dt.min(0.005), tn - age)
        }
        7 => (PTS1 * tm, tm - age),
        8 | 9 => {
            let dt = if age < ts[6] {
                PTS2 * (ts[4] - age)
            } else {
                PTS2 * (ts[5] - age)
            };
            (dt, tn - age)
        }
        _ => {
            let dt = (dt_prev * 10.0).clamp(0.1, 500.0);
            (dt, dt)
        }
    }
}

/// The variables SSE `hrdiag` receives by reference and may change.
#[derive(Debug, Clone)]
struct Vars {
    /// Effective initial mass (`mass`): follows the current mass on the MS.
    mass: f64,
    /// Age within the current phase sequence (`aj`, Myr).
    aj: f64,
    /// Current mass (`mt`).
    mt: f64,
    /// Stellar type (`kw`).
    kw: u8,
    /// Output of the last `star` call (`tm`, `tn`, `tscls`, `lums`, `GB`).
    trk: Track,
    /// Arguments `trk` was computed for: `(kw, mass bits, mt bits)`.
    trk_key: Option<(u8, u64, u64)>,
}

impl Vars {
    /// `trk = star(kw, mass, mt)`. `star` is pure, so the call is skipped
    /// when `trk` already holds exactly these arguments (SSE often repeats
    /// it within one step); results are bit-identical either way.
    fn set_track(&mut self, c: &GbCoeffs, kw: u8) {
        let key = (kw, self.mass.to_bits(), self.mt.to_bits());
        if self.trk_key != Some(key) {
            self.trk = star(c, kw, self.mass, self.mt);
            self.trk_key = Some(key);
        }
    }
}

/// One call of SSE `hrdiag`: updates `v` as the Fortran does and returns
/// `(r, lum, mc)` given the core mass `mc_in` from the previous step.
fn hrdiag(c: &GbCoeffs, v: &mut Vars, mc_in: f64, opts: &SseOptions) -> (f64, f64, f64) {
    let zp = c.zp;
    let mut mc = mc_in;
    let mut lum = 0.0;
    let mut r = 0.0;
    let mut mcx_core = 0.0;
    let mut mtc = 0.0;

    if v.kw <= 6 {
        let ts = v.trk.tscls;
        let tm = v.trk.tm;
        let tbagb = ts[2] + ts[3];
        let thg = ts[1] - tm;
        if v.aj < ts[1] {
            if v.aj < tm {
                // Main sequence
                mc = 0.0;
                let p = super::MsPoint::new(v.mass, c.z, v.aj / tm);
                lum = super::ms_luminosity_at(v.mass, &p);
                r = super::ms_radius_at(v.mass, &p);
                v.kw = if v.mass < zp[1] - 0.3 { 0 } else { 1 };
            } else {
                // Hertzsprung gap
                let mcx = mc;
                let tau = (v.aj - tm) / thg;
                mc = ((1.0 - tau) * mctmsf(v.mass) + tau) * hg_end_core_mass(c, &v.trk, v.mass);
                mc = mc.max(mcx);
                if mc >= v.mt {
                    core_exhausts_envelope(c, v, &mut mc);
                } else {
                    let lums = &v.trk.lums;
                    lum = lums[2] * (lums[3] / lums[2]).powf(tau);
                    let rtms = super::tms_radius(v.mass, c.z);
                    let rx = hg_end_radius(c, &v.trk, v.mass, v.mt);
                    r = rtms * (rx / rtms).powf(tau);
                    v.kw = 2;
                }
            }
        } else if v.aj < ts[2] {
            // First giant branch
            v.kw = 3;
            let gb = v.trk.gb;
            lum = lgbtf(v.aj, gb[1], &gb, ts[4], ts[5], ts[6]);
            mc = if v.mass <= zp[2] {
                mcgbf(lum, &gb, v.trk.lums[6])
            } else {
                let tau = (v.aj - ts[1]) / (ts[2] - ts[1]);
                let mcx = c.mcheif(v.mass, zp[2], zp[9]);
                let mcy = c.mcheif(v.mass, zp[2], zp[10]);
                mcx + (mcy - mcx) * tau
            };
            r = c.rgbf(v.mt, lum);
            if mc >= v.mt {
                core_exhausts_envelope(c, v, &mut mc);
            }
        } else if v.aj < tbagb {
            // Core helium burning
            if v.kw == 3 && v.mass <= zp[2] {
                v.mass = v.mt;
                v.set_track(c, v.kw);
                v.aj = v.trk.tscls[2];
            }
            let (l, rr, m) = core_helium_burning(c, &v.trk, v.mass, v.mt, v.aj);
            (lum, r, mc) = (l, rr, m);
            if mc >= v.mt {
                // Evolved MS naked helium star
                v.kw = 7;
                let xx = (v.aj - v.trk.tscls[2]) / v.trk.tscls[3];
                v.mass = v.mt;
                v.set_track(c, 7);
                v.aj = xx * v.trk.tm;
            } else {
                v.kw = 4;
            }
        } else {
            // Asymptotic giant branch
            let gb = v.trk.gb;
            let mcbagb = c.mcagbf(v.mass);
            let mut mcx = mcgbtf(tbagb, gb[8], &gb, ts[7], ts[8], ts[9]);
            let mut mcmax = MCH.max(0.773 * mcbagb - 0.35).max(1.05 * mcx);
            let mut naked = false;
            if v.aj < ts[13] {
                mcx = mcgbtf(v.aj, gb[8], &gb, ts[7], ts[8], ts[9]);
                mc = mcbagb;
                lum = lmcgbf(mcx, &gb);
                if v.mt <= mc {
                    // Envelope lost before the interior has finished burning:
                    // post-HeMS naked helium star.
                    v.kw = 9;
                    v.mt = mc;
                    v.mass = v.mt;
                    mc = mcx;
                    v.set_track(c, 9);
                    let he = &v.trk;
                    v.aj =
                        t_at_core_mass(mc, he.gb[8], &he.gb, he.tscls[4], he.tscls[5]).max(he.tm);
                    naked = true;
                } else {
                    v.kw = 5;
                }
            } else {
                v.kw = 6;
                mc = mcgbtf(v.aj, gb[2], &gb, ts[10], ts[11], ts[12]);
                lum = lmcgbf(mc, &gb);
                // Approximate third dredge-up by limiting Mc.
                let lambda = (0.3 + 0.001 * v.mass.powi(5)).min(0.9);
                let mc_tp = mcgbtf(ts[13], gb[2], &gb, ts[10], ts[11], ts[12]);
                mc -= lambda * (mc - mc_tp);
                mcx = mc;
                mcmax = v.mt.min(mcmax);
            }
            if !naked {
                r = c.ragbf(v.mt, lum, zp[2]);
                mcx_core = mcx;
                if mcmax - mcx < TINY {
                    v.aj = 0.0;
                    mc = mcmax;
                    if mc < MCH {
                        if opts.white_dwarf_mass == WhiteDwarfMass::Hpe1995 {
                            mc = hpe1995_white_dwarf_mass(c, v.mass);
                        }
                        v.mt = mc;
                        v.kw = if mcbagb < 1.6 { 11 } else { 12 };
                        v.mass = v.mt;
                    } else if mcbagb < 1.6 {
                        // No carbon ignition: no remnant after the SN.
                        v.kw = 15;
                        v.mt = 0.0;
                        lum = 1.0e-10;
                        r = 1.0e-10;
                    } else {
                        v.mt = compact_remnant_mass(mc, v.mt, opts);
                        mc = v.mt;
                        v.kw = if v.mt <= opts.max_neutron_star_mass {
                            13
                        } else {
                            14
                        };
                    }
                }
            }
        }
    }

    if (7..=9).contains(&v.kw) {
        // Naked helium star
        let rx = rzhef(v.mt);
        if v.aj < v.trk.tm {
            v.kw = 7;
            let tau = v.aj / v.trk.tm;
            let am = (0.85 - 0.08 * v.mass).max(0.0);
            lum = v.trk.lums[1] * (1.0 + 0.45 * tau + am * tau * tau);
            let am = (0.4 - 0.22 * v.mt.log10()).max(0.0);
            r = rx * (1.0 + am * (tau - tau.powi(6)));
            mc = 0.0;
            if v.mt < zp[10] {
                v.kw = 10;
            }
        } else {
            // Helium shell burning
            v.kw = 8;
            let gb = v.trk.gb;
            let ts = v.trk.tscls;
            lum = lgbtf(v.aj, gb[8], &gb, ts[4], ts[5], ts[6]);
            r = rhehgf(v.mt, lum, rx, v.trk.lums[2]);
            let rg = rhegbf(lum);
            if r >= rg {
                v.kw = 9;
                r = rg;
            }
            mc = mcgbf(lum, &gb, v.trk.lums[6]);
            mtc = helium_mtc(v.mt);
            let mcmax = mtc.min(MCH.max(0.773 * v.mass - 0.35));
            if mcmax - mc < TINY {
                v.aj = 0.0;
                mc = mcmax;
                if mc < MCH {
                    if v.mass < 1.6 {
                        v.mt = mc.max((mc + 0.31) / 1.45);
                        v.kw = 11;
                    } else {
                        v.mt = mc;
                        v.kw = 12;
                    }
                    v.mass = v.mt;
                } else if v.mass < 1.6 {
                    v.kw = 15;
                    v.mt = 0.0;
                    lum = 1.0e-10;
                    r = 1.0e-10;
                } else {
                    v.mt = compact_remnant_mass(mc, v.mt, opts);
                    mc = v.mt;
                    v.kw = if v.mt <= opts.max_neutron_star_mass {
                        13
                    } else {
                        14
                    };
                }
            }
        }
    }

    if (10..=12).contains(&v.kw) {
        mc = v.mt;
        if mc >= MCH {
            // Accretion-induced collapse (not reached without accretion).
            v.aj = 0.0;
            if v.kw == 12 {
                v.kw = 13;
                v.mt = 1.3;
            } else {
                v.kw = 15;
                v.mt = 0.0;
                lum = 1.0e-10;
                r = 1.0e-10;
            }
        } else {
            let wd = white_dwarf(c, v.kw, v.mt, v.aj, opts);
            lum = wd.lum;
            r = wd.r;
        }
    }
    if v.kw == 13 {
        mc = v.mt;
        if mc > opts.max_neutron_star_mass {
            v.kw = 14;
            v.aj = 0.0;
        } else {
            lum = neutron_star_luminosity(v.mt, v.aj);
            r = NS_RADIUS;
        }
    }
    if v.kw == 14 {
        mc = v.mt;
        lum = 1.0e-10;
        r = 4.24e-6 * v.mt;
    }

    // Core L and R, then perturb L and R for a small envelope.
    if (2..=9).contains(&v.kw) && v.kw != 7 {
        let (lx, rx) = core_luminosity_radius(c, &v.trk, v.kw, v.mass, mc, mcx_core, v.aj, opts);
        if v.kw == 4 || v.kw == 5 {
            // SSE re-calls `star` with the current type after using the core
            // star's parameters, which refreshes `tn` for the new type.
            v.set_track(c, v.kw);
        }
        let mew = if v.kw >= 8 {
            ((mtc - mc) / mtc) * 5.0
        } else {
            ((v.mt - mc) / v.mt) * (lum / LUM0).powf(KAP).clamp(1.2, 5.0)
        };
        (lum, r) = perturb(v.mt, mew, lum, r, lx, rx);
    }
    (r, lum, mc)
}

/// HG or GB core reaching the total mass (SSE `hrdiag`): a zero-age naked
/// helium star above M_HeF, otherwise a zero-age helium white dwarf.
fn core_exhausts_envelope(c: &GbCoeffs, v: &mut Vars, mc: &mut f64) {
    v.aj = 0.0;
    if v.mass > c.zp[2] {
        *mc = 0.0;
        v.mass = v.mt;
        v.kw = 7;
        v.set_track(c, 7);
    } else {
        *mc = v.mt;
        v.mass = v.mt;
        v.kw = 10;
    }
}

/// Evolve with winds from the given starting type (1 for a ZAMS star, 7 for
/// a helium ZAMS star) and report the state at each age in `ages_myr`
/// (ascending). Port of SSE `evolv1` for a single star.
pub(super) fn evolve(
    c: &GbCoeffs,
    kw0: u8,
    mass0: f64,
    ages_myr: &[f64],
    opts: &SseOptions,
) -> Vec<HrState> {
    let mut out = Vec::with_capacity(ages_myr.len());
    let Some(&first) = ages_myr.first() else {
        return out;
    };
    let neta = opts.reimers_eta;
    let hewind = opts.helium_wind;

    let mut v = Vars {
        mass: mass0,
        aj: 0.0,
        mt: mass0,
        kw: kw0,
        trk: star(c, kw0, mass0, mass0),
        trk_key: Some((kw0, mass0.to_bits(), mass0.to_bits())),
    };
    let (mut r, mut lum, mut mc) = (0.0, 0.0, 0.0);
    let (mut epoch, mut tphys, mut dtm) = (0.0, 0.0, 0.0);
    let mut ajhold = 0.0;
    let mut target = 0;
    let mut tsave = first;
    let state = |v: &Vars, r: f64, lum: f64, mc: f64| HrState {
        kw: v.kw,
        mt: v.mt,
        mc,
        lum,
        r,
    };

    for j in 1..=MAX_STEPS {
        // Mass lost over the previous step.
        let mut dms = 0.0;
        if neta > TINY && j > 1 {
            dms = mlwind(v.kw, lum, r, v.mt, mc, c.z, neta, hewind) * 1.0e6 * dtm;
            if v.kw < 10 {
                let dml = v.mt - mc;
                if dml < dms {
                    dtm *= dml / dms;
                    dms = dml;
                }
            }
        }
        // Limit to 1% mass loss.
        if dms > 0.01 * v.mt {
            dtm = 0.01 * v.mt * dtm / dms;
            dms = 0.01 * v.mt;
        }
        // Update the mass and reset the epoch of a MS (or HG) star.
        if dms > 0.0 {
            v.mt -= dms;
            if v.kw <= 2 || v.kw == 7 {
                let m0 = v.mass;
                let mc1 = mc;
                v.mass = v.mt;
                let tmold = v.trk.tm;
                let tbgold = v.trk.tscls[1];
                v.set_track(c, v.kw);
                if v.kw == 2 {
                    if v.trk.gb[9] < mc1 || m0 > c.zp[3] {
                        v.mass = m0;
                    } else {
                        let t = v.trk.tm
                            + (v.trk.tscls[1] - v.trk.tm) * (ajhold - tmold) / (tbgold - tmold);
                        epoch = tphys - t;
                    }
                } else {
                    epoch = tphys - ajhold * v.trk.tm / tmold;
                }
            }
        }
        tphys += dtm;
        v.aj = tphys - epoch;
        v.set_track(c, v.kw);
        let kwold = v.kw;
        (r, lum, mc) = hrdiag(c, &mut v, mc, opts);

        if v.kw == 15 && (j == 1 || v.kw != kwold) {
            // Massless remnant: SSE stops here.
            break;
        }
        epoch = tphys - v.aj;
        while tphys >= tsave {
            out.push(state(&v, r, lum, mc));
            target += 1;
            match ages_myr.get(target) {
                Some(&t) => tsave = t,
                None => return out,
            }
        }

        // Choose the next step.
        let rm0 = r;
        ajhold = v.aj;
        let kwold = v.kw;
        let (dt, dtr) = deltat(v.kw, v.aj, v.trk.tm, v.trk.tn, &v.trk.tscls, dtm);
        dtm = dt;
        let m0 = v.mass;
        let mut it = 0;
        // Trial `hrdiag` calls below share `v` with the run, exactly as the
        // Fortran shares its by-reference arguments.
        let mut limit_radius = true;
        if dtr - dtm <= TOL && v.kw <= 9 {
            // Type change ahead: check the radius jump at the boundary.
            v.aj = v.aj.max(v.aj * (1.0 - EPS) + dtr);
            let (r1, _, _) = hrdiag(c, &mut v, mc, opts);
            let dr = r1 - rm0;
            if dr.abs() > 0.1 * rm0 {
                dtm = dtr - ajhold * EPS;
                dtm = ALPHA2 * r1.max(rm0) * dtm / dr.abs();
            } else {
                dtm = dtr;
                limit_radius = false;
            }
        }
        // Limit the radius change to 10% (assuming no further mass loss).
        if limit_radius {
            loop {
                v.aj = ajhold + dtm;
                let (r1, _, _) = hrdiag(c, &mut v, mc, opts);
                let dr = r1 - rm0;
                it += 1;
                if it == 20 && v.kw == 4 {
                    break;
                }
                if it > 30 {
                    tracing::warn!(
                        kw = v.kw,
                        mass = v.mass,
                        "sse: time-step radius control did not converge"
                    );
                    break;
                }
                if dr.abs() > 0.1 * rm0 {
                    dtm = ALPHA2 * rm0.max(r1) * dtm / dr.abs();
                    if it >= 20 {
                        dtm *= 0.5;
                    }
                } else {
                    break;
                }
            }
        }
        // Undo a type change made by the trial calls.
        if v.kw != kwold {
            v.kw = kwold;
            v.mass = m0;
            v.set_track(c, v.kw);
        }
        dtm = dtm.max(1.0e-7 * v.aj).min(tsave - tphys);
    }
    // Massless remnant or step limit: report the final state for the rest.
    if out.len() < ages_myr.len() && v.kw != 15 {
        tracing::warn!(mass = mass0, "sse: evolution stopped at the step limit");
    }
    let last = state(&v, r, lum, mc);
    out.resize(ages_myr.len(), last);
    out
}
