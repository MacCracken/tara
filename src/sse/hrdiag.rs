//! Port of SSE `hrdiag.f` as a stateless evaluator at constant mass.
//!
//! Hurley's `hrdiag` is called once per time step and carries the stellar
//! type and age between calls. Here every in-phase quantity is evaluated
//! directly from the age, and the events that change the evolutionary path
//! (core mass reaching the total mass, end of the AGB, end of a naked helium
//! star) are located analytically with the same inverse relations SSE `star`
//! uses for its own timescales. Within each phase the formulae are those of
//! `hrdiag.f`, line for line, including the small-envelope perturbation.
//! Convective-envelope properties (`mrenv`) are not computed.

use super::giant::{
    GbCoeffs, MCH, lgbtf, lmcgbf, lpertf, mcgbf, mcgbtf, mctmsf, rhegbf, rhehgf, rpertf, rzhef,
    t_at_core_mass,
};
use super::track::{Track, star};
use super::{NsBhMass, SseOptions, WhiteDwarfCooling, WhiteDwarfMass};

/// Mass above which HM stars ignite helium at R_min on the HG (SSE `mlp`).
const MLP: f64 = 12.0;
/// SSE `tiny`.
pub(super) const TINY: f64 = 1.0e-14;
/// Perturbation luminosity scale (SSE `lum0`).
pub(super) const LUM0: f64 = 7.0e4;
/// Perturbation exponent (SSE `kap`).
pub(super) const KAP: f64 = -0.5;
/// White-dwarf cooling composition factors (SSE `ahe`, `aco`).
const AHE: f64 = 4.0;
const ACO: f64 = 16.0;

/// Stellar state produced by the evaluator (Hurley `kw` plus L, R, masses).
#[derive(Debug, Clone, Copy)]
pub(super) struct HrState {
    /// Hurley stellar type 0–15.
    pub(super) kw: u8,
    /// Current total mass (M☉).
    pub(super) mt: f64,
    /// Core mass (M☉).
    pub(super) mc: f64,
    /// Luminosity (L☉).
    pub(super) lum: f64,
    /// Radius (R☉).
    pub(super) r: f64,
}

/// Evolve a star of initial `mass` (M☉) at constant mass to `age` (Myr).
pub(super) fn evolve(c: &GbCoeffs, mass: f64, age: f64, opts: &SseOptions) -> HrState {
    let mt = mass;
    // t_MS needs only t_BGB and the hook fraction, so main-sequence stars
    // (the common case) skip the rest of `star`.
    let mu = super::thook_fraction(mass, super::zeta(c.z));
    let tm = mu.max(c.zp[8]) * super::t_bgb(mass, c.z);
    if age < tm || mass < 0.1 {
        // Below 0.1 M☉ SSE has no post-MS model: hold the TMS state.
        return main_sequence(c, mass, (age / tm).min(1.0));
    }
    let trk = star(c, 1, mass, mt);
    let ts = &trk.tscls;

    // Events in order: the first one reached determines the path.
    if let Some(ev) = core_reaches_total_mass(c, &trk, mass, mt)
        && age >= ev.time
    {
        return after_core_event(c, mt, age, &ev, opts);
    }
    let end = agb_end(c, &trk, mass, mt);
    if age >= end.time {
        return remnant(c, mass, end.mc, end.mcbagb, age - end.time, opts);
    }

    let tbagb = ts[2] + ts[3];
    let kw = if age < ts[1] {
        2
    } else if age < ts[2] {
        3
    } else if age < tbagb {
        4
    } else if age < ts[13] {
        5
    } else {
        6
    };
    // SSE calls `star` with the current type before `hrdiag`; only the AGB
    // types change the result (through `tn`).
    let trk = if kw >= 5 { star(c, kw, mass, mt) } else { trk };
    giant(c, &trk, kw, mass, mt, age, opts)
}

/// Evolve a naked helium star of initial `mass` from its helium ZAMS to `age` (Myr).
pub(super) fn evolve_helium_star(c: &GbCoeffs, mass: f64, age: f64, opts: &SseOptions) -> HrState {
    helium_star(c, mass, age, opts)
}

/// Age (Myr) at which a star of initial `mass` becomes a remnant at constant mass.
pub(super) fn remnant_formation_time(c: &GbCoeffs, trk: &Track, mass: f64) -> f64 {
    let mt = mass;
    if let Some(ev) = core_reaches_total_mass(c, trk, mass, mt) {
        return match ev.kind {
            CoreEvent::HeliumWhiteDwarf => ev.time,
            CoreEvent::ZeroAgeHeliumStar | CoreEvent::EvolvedHeliumStar { .. } => {
                if mt < c.zp[10] {
                    // Becomes a helium white dwarf at once.
                    ev.time
                } else {
                    let he = star(c, 7, mt, mt);
                    let start = match ev.kind {
                        CoreEvent::EvolvedHeliumStar { fraction } => fraction * he.tm,
                        _ => 0.0,
                    };
                    ev.time + (he.tscls[14] - start).max(0.0)
                }
            }
        };
    }
    agb_end(c, trk, mass, mt).time
}

/// Main-sequence state at fractional age `tau` (SSE `hrdiag`, `aj < tm`).
fn main_sequence(c: &GbCoeffs, mass: f64, tau: f64) -> HrState {
    let p = super::MsPoint::new(mass, c.z, tau);
    let kw = if mass < c.zp[1] - 0.3 { 0 } else { 1 };
    HrState {
        kw,
        mt: mass,
        mc: 0.0,
        lum: super::ms_luminosity_at(mass, &p),
        r: super::ms_radius_at(mass, &p),
    }
}

/// Core mass at the end of the HG (SSE `hrdiag`, start of the HG block).
pub(super) fn hg_end_core_mass(c: &GbCoeffs, trk: &Track, mass: f64) -> f64 {
    let zp = &c.zp;
    if mass <= zp[2] {
        mcgbf(trk.lums[3], &trk.gb, trk.lums[6])
    } else if mass <= zp[3] {
        c.mcheif(mass, zp[2], zp[9])
    } else {
        c.mcheif(mass, zp[2], zp[10])
    }
}

/// Radius the Hertzsprung gap ends at (SSE `hrdiag`, `rx` in the HG block):
/// the GB radius at L_EHG, or for M > M_FGB the minimum CHeB radius,
/// blended towards the GB radius below 12 M☉.
pub(super) fn hg_end_radius(c: &GbCoeffs, trk: &Track, mass: f64, mt: f64) -> f64 {
    let zp = &c.zp;
    let lums = &trk.lums;
    let rg = c.rgbf(mt, lums[3]);
    if mass <= zp[3] {
        return rg;
    }
    // He ignition and the end of the HG occur at R_min.
    let rmin = c.rminf(mass);
    let ry = c.ragbf(mt, lums[4], zp[2]);
    let mut rx = rmin.min(ry);
    if mass <= MLP {
        let texp = (mass / MLP).ln() / (zp[3] / MLP).ln();
        rx = rmin * (rg / rmin).powf(texp);
    }
    if c.tblf(mass, zp[2], zp[3]) < TINY {
        rx = ry;
    }
    rx
}

/// How the star continues once its core mass reaches its total mass.
#[derive(Debug, Clone, Copy)]
enum CoreEvent {
    /// Zero-age naked helium star (HG or GB, M > Mhef).
    ZeroAgeHeliumStar,
    /// Zero-age helium white dwarf (HG or GB, M ≤ Mhef).
    HeliumWhiteDwarf,
    /// Evolved naked helium star (CHeB): helium age = fraction × t_HeMS.
    EvolvedHeliumStar { fraction: f64 },
}

/// An event time together with what happens there.
#[derive(Debug, Clone, Copy)]
struct Event {
    time: f64,
    kind: CoreEvent,
}

/// First time (Myr) at which the core mass reaches the total mass, if it does
/// before the AGB (SSE `hrdiag` tests `mc.ge.mt` on the HG, GB and CHeB).
fn core_reaches_total_mass(c: &GbCoeffs, trk: &Track, mass: f64, mt: f64) -> Option<Event> {
    let zp = &c.zp;
    let ts = &trk.tscls;
    let early = if mass > zp[2] {
        CoreEvent::ZeroAgeHeliumStar
    } else {
        CoreEvent::HeliumWhiteDwarf
    };

    // HG: Mc = ((1 − τ)·η + τ)·Mc,end, increasing in τ.
    let thg = ts[1] - trk.tm;
    let mc_end = hg_end_core_mass(c, trk, mass);
    if mc_end >= mt && thg > 0.0 {
        let eta = mctmsf(mass);
        let tau = ((mt / mc_end - eta) / (1.0 - eta)).max(0.0);
        if tau < 1.0 {
            return Some(Event {
                time: trk.tm + tau * thg,
                kind: early,
            });
        }
    }
    // GB (only for M ≤ Mfgb, where tscls(2) > tscls(1)).
    if ts[2] > ts[1] {
        if mass <= zp[2] {
            let mc_hei = mcgbf(trk.lums[4], &trk.gb, trk.lums[6]);
            if mc_hei >= mt {
                let t = t_at_core_mass(mt, trk.gb[1], &trk.gb, ts[4], ts[5]).max(ts[1]);
                if t < ts[2] {
                    return Some(Event {
                        time: t,
                        kind: early,
                    });
                }
            }
        } else {
            let mcx = c.mcheif(mass, zp[2], zp[9]);
            let mcy = c.mcheif(mass, zp[2], zp[10]);
            if mcy >= mt && mcy > mcx {
                let tau = ((mt - mcx) / (mcy - mcx)).max(0.0);
                if tau < 1.0 {
                    return Some(Event {
                        time: ts[1] + tau * (ts[2] - ts[1]),
                        kind: early,
                    });
                }
            }
        }
    }
    // CHeB: Mc = Mc,x + (Mc,BAGB − Mc,x)·τ.
    let mcx = if mass <= zp[2] {
        mcgbf(trk.lums[4], &trk.gb, trk.lums[6])
    } else {
        c.mcheif(mass, zp[2], zp[10])
    };
    let mcbagb = c.mcagbf(mass);
    if mcbagb >= mt && mcbagb > mcx {
        let tau = ((mt - mcx) / (mcbagb - mcx)).max(0.0);
        if tau < 1.0 {
            return Some(Event {
                time: ts[2] + tau * ts[3],
                kind: CoreEvent::EvolvedHeliumStar { fraction: tau },
            });
        }
    }
    None
}

/// Continue from a core-mass event to `age`.
fn after_core_event(c: &GbCoeffs, mt: f64, age: f64, ev: &Event, opts: &SseOptions) -> HrState {
    let dt = age - ev.time;
    match ev.kind {
        CoreEvent::ZeroAgeHeliumStar => helium_star(c, mt, dt, opts),
        CoreEvent::HeliumWhiteDwarf => white_dwarf(c, 10, mt, dt, opts),
        CoreEvent::EvolvedHeliumStar { fraction } => {
            let tm_he = super::giant::themsf(mt);
            helium_star(c, mt, fraction * tm_he + dt, opts)
        }
    }
}

/// End of the AGB for a star that reaches it.
#[derive(Debug, Clone, Copy)]
struct AgbEnd {
    /// Time (Myr) at which the core reaches its maximum.
    time: f64,
    /// Core mass at that moment (M☉).
    mc: f64,
    /// Core mass at the base of the AGB (M☉); selects the remnant type.
    mcbagb: f64,
}

/// When and with what core mass the AGB ends (SSE `hrdiag`, `mcmax-mcx < tiny`).
fn agb_end(c: &GbCoeffs, trk: &Track, mass: f64, mt: f64) -> AgbEnd {
    let ts = &trk.tscls;
    let gb = &trk.gb;
    let tbagb = ts[2] + ts[3];
    let mcbagb = c.mcagbf(mass);
    let mc_bagb_c = mcgbtf(tbagb, gb[8], gb, ts[7], ts[8], ts[9]);
    let mcmax = MCH.max(0.773 * mcbagb - 0.35).max(1.05 * mc_bagb_c);
    // Early AGB: the CO core reaches Mc,max before the first thermal pulse.
    let t_eagb = t_at_core_mass(mcmax, gb[8], gb, ts[7], ts[8]);
    if t_eagb < ts[13] {
        return AgbEnd {
            time: t_eagb.max(tbagb),
            mc: mcmax,
            mcbagb,
        };
    }
    // TP-AGB: the dredge-up-limited core reaches min(Mt, Mc,max).
    let lambda = (0.3 + 0.001 * mass.powi(5)).min(0.9);
    let mc_tp = mcgbtf(ts[13], gb[2], gb, ts[10], ts[11], ts[12]);
    let target = mt.min(mcmax);
    let raw = (target - lambda * mc_tp) / (1.0 - lambda);
    let t_tp = t_at_core_mass(raw, gb[2], gb, ts[10], ts[11]).max(ts[13]);
    AgbEnd {
        time: t_tp,
        mc: target,
        mcbagb,
    }
}

/// HG, GB, CHeB and AGB states (SSE `hrdiag`, `kw` 2–6).
fn giant(
    c: &GbCoeffs,
    trk: &Track,
    kw: u8,
    mass: f64,
    mt: f64,
    aj: f64,
    opts: &SseOptions,
) -> HrState {
    let zp = &c.zp;
    let ts = &trk.tscls;
    let lums = &trk.lums;
    let gb = &trk.gb;
    let (lum, r, mc, mcx) = match kw {
        2 => {
            let thg = ts[1] - trk.tm;
            let rtms = super::tms_radius(mass, c.z);
            let tau = (aj - trk.tm) / thg;
            let mc = ((1.0 - tau) * mctmsf(mass) + tau) * hg_end_core_mass(c, trk, mass);
            let lum = lums[2] * (lums[3] / lums[2]).powf(tau);
            let rx = hg_end_radius(c, trk, mass, mt);
            (lum, rtms * (rx / rtms).powf(tau), mc, 0.0)
        }
        3 => {
            let lum = lgbtf(aj, gb[1], gb, ts[4], ts[5], ts[6]);
            let mc = if mass <= zp[2] {
                // Degenerate He core growing on the GB
                mcgbf(lum, gb, lums[6])
            } else {
                // Non-degenerate core growing only slightly
                let tau = (aj - ts[1]) / (ts[2] - ts[1]);
                let mcx = c.mcheif(mass, zp[2], zp[9]);
                let mcy = c.mcheif(mass, zp[2], zp[10]);
                mcx + (mcy - mcx) * tau
            };
            (lum, c.rgbf(mt, lum), mc, 0.0)
        }
        4 => {
            let (lum, r, mc) = core_helium_burning(c, trk, mass, mt, aj);
            (lum, r, mc, 0.0)
        }
        _ => {
            // AGB: the He core stays constant until the CO core catches it at Ltp.
            let mcbagb = c.mcagbf(mass);
            if kw == 5 {
                let mcx = mcgbtf(aj, gb[8], gb, ts[7], ts[8], ts[9]);
                let lum = lmcgbf(mcx, gb);
                (lum, c.ragbf(mt, lum, zp[2]), mcbagb, mcx)
            } else {
                let mc_raw = mcgbtf(aj, gb[2], gb, ts[10], ts[11], ts[12]);
                let lum = lmcgbf(mc_raw, gb);
                // Approximate third dredge-up by limiting Mc.
                let lambda = (0.3 + 0.001 * mass.powi(5)).min(0.9);
                let mc_tp = mcgbtf(ts[13], gb[2], gb, ts[10], ts[11], ts[12]);
                let mc = mc_raw - lambda * (mc_raw - mc_tp);
                (lum, c.ragbf(mt, lum, zp[2]), mc, mc)
            }
        }
    };

    // Core luminosity and radius (what the star would become), then perturb
    // L and R for a small envelope.
    let (lx, rx) = core_luminosity_radius(c, trk, kw, mass, mc, mcx, aj, opts);
    let mew = ((mt - mc) / mt) * (lum / LUM0).powf(KAP).clamp(1.2, 5.0);
    let (lum, r) = perturb(mt, mew, lum, r, lx, rx);
    HrState { kw, mt, mc, lum, r }
}

/// Luminosity and radius of the core a giant would leave behind (SSE
/// `hrdiag`, the `lx`/`rx` block before the envelope perturbation), for
/// `kw` 2–9. `mcx` is the CO core on the early AGB (`kw` = 5).
#[allow(clippy::too_many_arguments)]
pub(super) fn core_luminosity_radius(
    c: &GbCoeffs,
    trk: &Track,
    kw: u8,
    mass: f64,
    mc: f64,
    mcx: f64,
    aj: f64,
    opts: &SseOptions,
) -> (f64, f64) {
    let zp = &c.zp;
    let ts = &trk.tscls;
    let tbagb = ts[2] + ts[3];
    match kw {
        2 | 3 => {
            if mass > zp[2] {
                (super::giant::lzhef(mc), rzhef(mc))
            } else {
                (wd_luminosity_at_birth(c, mc, AHE, opts), wd_radius(mc))
            }
        }
        4 => {
            let tau = (aj - ts[2]) / ts[3];
            let he = star(c, 7, mc, mc);
            let am = (0.85 - 0.08 * mc).max(0.0);
            let lx = he.lums[1] * (1.0 + 0.45 * tau + am * tau * tau);
            let am = (0.4 - 0.22 * mc.log10()).max(0.0);
            (lx, rzhef(mc) * (1.0 + am * (tau - tau.powi(6))))
        }
        5 => {
            let tau = if trk.tn > tbagb {
                3.0 * (aj - tbagb) / (trk.tn - tbagb)
            } else {
                0.0
            };
            let he = star(c, 9, mc, mc);
            let mut lx = lmcgbf(mcx, &he.gb);
            if tau < 1.0 {
                lx = he.lums[2] * (lx / he.lums[2]).powf(tau);
            }
            let rx = rhehgf(mc, lx, rzhef(mc), he.lums[2]).min(rhegbf(lx));
            (lx, rx)
        }
        _ => (wd_luminosity_at_birth(c, mc, ACO, opts), wd_radius(mc)),
    }
}

/// Core-helium-burning L, R and core mass (SSE `hrdiag`, `kw` = 4).
pub(super) fn core_helium_burning(
    c: &GbCoeffs,
    trk: &Track,
    mass: f64,
    mt: f64,
    aj: f64,
) -> (f64, f64, f64) {
    let zp = &c.zp;
    let ts = &trk.tscls;
    let lums = &trk.lums;
    let mcx = if mass <= zp[2] {
        mcgbf(lums[4], &trk.gb, lums[6])
    } else {
        c.mcheif(mass, zp[2], zp[10])
    };
    let tau = (aj - ts[2]) / ts[3];
    let mc = mcx + (c.mcagbf(mass) - mcx) * tau;
    let cube_root = |x: f64| x.powf(1.0 / 3.0);

    let (lum, r) = if mass <= zp[2] {
        let lx = lums[5];
        let ly = lums[7];
        let rx = c.rzahbf(mt, mc, zp[2]);
        let rg = c.rgbf(mt, lx);
        let mut rmin = rg * zp[13].powf(mass / zp[2]);
        let texp = (rmin / rx).clamp(0.4, 2.5);
        let ry = c.ragbf(mt, ly, zp[2]);
        let taul = if rmin < rx {
            cube_root((rx / rmin).ln())
        } else {
            rmin = rx;
            0.0
        };
        let tauh = cube_root((ry / rmin).ln());
        let tau2 = taul * (tau - 1.0) + tauh * tau;
        (
            lx * (ly / lx).powf(tau.powf(texp)),
            rmin * tau2.abs().powi(3).exp(),
        )
    } else if mass > zp[3] {
        // HM stars: a blue phase before tloop, then a red-giant phase.
        let tbl = c.tblf(mass, zp[2], zp[3]);
        let tloop = ts[2] + tbl * ts[3];
        let rg = c.rgbf(mt, lums[4]);
        let mut rx = c.ragbf(mt, lums[4], zp[2]);
        let rmin = c.rminf(mass).min(rx);
        rx = if mass <= MLP {
            let texp = (mass / MLP).ln() / (zp[3] / MLP).ln();
            rmin * (rg / rmin).powf(texp)
        } else {
            rmin
        };
        let texp = (rmin / rx).clamp(0.4, 2.5);
        let lum = lums[4] * (lums[7] / lums[4]).powf(tau.powf(texp));
        let r = if aj < tloop {
            let ly = lums[4] * (lums[7] / lums[4]).powf(tbl.powf(texp));
            let ry = c.ragbf(mt, ly, zp[2]);
            let taul = if (rmin - rx).abs() > TINY {
                cube_root((rx / rmin).ln())
            } else {
                0.0
            };
            let tauh = if ry > rmin {
                cube_root((ry / rmin).ln())
            } else {
                0.0
            };
            let tau = (aj - ts[2]) / (tbl * ts[3]);
            let tau2 = taul * (tau - 1.0) + tauh * tau;
            rmin * tau2.abs().powi(3).exp()
        } else {
            c.ragbf(mt, lum, zp[2])
        };
        (lum, r)
    } else {
        // IM stars: a red-giant phase before tloop, then a blue loop.
        let tau2 = 1.0 - c.tblf(mass, zp[2], zp[3]);
        let tloop = ts[2] + tau2 * ts[3];
        if aj < tloop {
            let tau = (tloop - aj) / (tau2 * ts[3]);
            let lum = lums[5] * (lums[4] / lums[5]).powf(tau.powi(3));
            (lum, c.rgbf(mt, lum))
        } else {
            let lx = lums[5];
            let ly = lums[7];
            let rx = c.rgbf(mt, lx);
            let mut rmin = c.rminf(mt);
            let texp = (rmin / rx).clamp(0.4, 2.5);
            let ry = c.ragbf(mt, ly, zp[2]);
            let taul = if rmin < rx {
                cube_root((rx / rmin).ln())
            } else {
                rmin = rx;
                0.0
            };
            let tauh = cube_root((ry / rmin).ln());
            let tau = (aj - tloop) / (ts[3] - (tloop - ts[2]));
            let tau2 = taul * (tau - 1.0) + tauh * tau;
            (
                lx * (ly / lx).powf(tau.powf(texp)),
                rmin * tau2.abs().powi(3).exp(),
            )
        }
    };
    (lum, r, mc)
}

/// Naked helium star of mass `mass` at helium age `aj` (SSE `hrdiag`, `kw` 7–9).
fn helium_star(c: &GbCoeffs, mass: f64, aj: f64, opts: &SseOptions) -> HrState {
    let mt = mass;
    let trk = star(c, 7, mass, mt);
    if aj < trk.tm {
        // Helium main sequence
        if mt < c.zp[10] {
            // SSE turns light helium stars straight into He white dwarfs;
            // the cooling age keeps counting from the helium-star birth.
            return white_dwarf(c, 10, mt, aj, opts);
        }
        let tau = aj / trk.tm;
        let am = (0.85 - 0.08 * mass).max(0.0);
        let lum = trk.lums[1] * (1.0 + 0.45 * tau + am * tau * tau);
        let am = (0.4 - 0.22 * mt.log10()).max(0.0);
        let r = rzhef(mt) * (1.0 + am * (tau - tau.powi(6)));
        return HrState {
            kw: 7,
            mt,
            mc: 0.0,
            lum,
            r,
        };
    }
    let ts = &trk.tscls;
    if aj >= ts[14] {
        // Core has reached Mc,max: remnant.
        let mtc = helium_mtc(mt);
        let mcmax = mtc.min(MCH.max(0.773 * mass - 0.35));
        return helium_remnant(c, mass, mcmax, aj - ts[14], opts);
    }
    // Helium shell burning (HG, then GB once R reaches the GB radius).
    let gb = &trk.gb;
    let lum = lgbtf(aj, gb[8], gb, ts[4], ts[5], ts[6]);
    let mut r = rhehgf(mt, lum, rzhef(mt), trk.lums[2]);
    let rg = rhegbf(lum);
    let mut kw = 8;
    if r >= rg {
        kw = 9;
        r = rg;
    }
    let mc = mcgbf(lum, gb, trk.lums[6]);
    let mtc = helium_mtc(mt);
    let lx = wd_luminosity_at_birth(c, mc, ACO, opts);
    let rx = wd_radius(mc);
    let mew = ((mtc - mc) / mtc) * 5.0;
    let (lum, r) = perturb(mt, mew, lum, r, lx, rx);
    HrState { kw, mt, mc, lum, r }
}

/// SSE `hrdiag`'s `mtc = MIN(mt, 1.45*mt - 0.31)` for naked helium giants.
///
/// Unlike `star`, `hrdiag` has no fallback for non-positive values; it only
/// matters below 0.214 M☉, which helium giants reach only through winds.
pub(super) fn helium_mtc(mt: f64) -> f64 {
    mt.min(1.45 * mt - 0.31)
}

/// Remnant of a naked helium star whose core reached `mc` (SSE `hrdiag`, `kw` 8/9).
fn helium_remnant(c: &GbCoeffs, mass: f64, mc: f64, age: f64, opts: &SseOptions) -> HrState {
    if mc < MCH {
        if mass < 1.6 {
            white_dwarf(c, 11, mc.max((mc + 0.31) / 1.45), age, opts)
        } else {
            white_dwarf(c, 12, mc, age, opts)
        }
    } else if mass < 1.6 {
        massless_remnant()
    } else {
        compact_object(mc, mass, age, opts)
    }
}

/// Remnant at the end of the AGB (SSE `hrdiag`, `mcmax-mcx < tiny`).
fn remnant(c: &GbCoeffs, mass: f64, mc: f64, mcbagb: f64, age: f64, opts: &SseOptions) -> HrState {
    if mc < MCH {
        let mc = match opts.white_dwarf_mass {
            WhiteDwarfMass::CoreMass => mc,
            WhiteDwarfMass::Hpe1995 => hpe1995_white_dwarf_mass(c, mass),
        };
        let kw = if mcbagb < 1.6 { 11 } else { 12 };
        white_dwarf(c, kw, mc, age, opts)
    } else if mcbagb < 1.6 {
        // Not massive enough to ignite carbon: no remnant after the SN.
        massless_remnant()
    } else {
        compact_object(mc, mass, age, opts)
    }
}

/// White-dwarf initial–final mass relation of Han, Podsiadlowski & Eggleton
/// (1995, MNRAS 272, 800), SSE `ifflag` ≥ 1.
pub(super) fn hpe1995_white_dwarf_mass(c: &GbCoeffs, mass: f64) -> f64 {
    let mc = if c.zp[14] >= 1.0e-8 {
        let mc = (0.36 + 0.104 * mass).min(0.58 + 0.061 * mass);
        let mc = (0.54 + 0.042 * mass).max(mc);
        if mass < 1.0 { 0.46 } else { mc }
    } else {
        let mc = (0.29 + 0.178 * mass).min(0.65 + 0.062 * mass);
        (0.54 + 0.073 * mass).max(mc)
    };
    mc.min(MCH)
}

/// Neutron star or black hole from a core of mass `mc` (SSE `nsflag`).
fn compact_object(mc: f64, mt: f64, age: f64, opts: &SseOptions) -> HrState {
    let m_rem = compact_remnant_mass(mc, mt, opts);
    if m_rem <= opts.max_neutron_star_mass {
        HrState {
            kw: 13,
            mt: m_rem,
            mc: m_rem,
            lum: neutron_star_luminosity(m_rem, age),
            r: NS_RADIUS,
        }
    } else {
        HrState {
            kw: 14,
            mt: m_rem,
            mc: m_rem,
            lum: 1.0e-10,
            r: 4.24e-6 * m_rem,
        }
    }
}

/// Neutron-star radius used by SSE (R☉, about 10 km).
pub(super) const NS_RADIUS: f64 = 1.4e-5;

/// Neutron-star luminosity at age `age` (Myr) since formation (SSE `hrdiag`).
pub(super) fn neutron_star_luminosity(mt: f64, age: f64) -> f64 {
    0.02 * mt.powf(0.67) / age.max(0.1).powi(2)
}

/// Neutron-star or black-hole mass from a core of mass `mc` in a star of
/// current mass `mt` (SSE `nsflag`).
pub(super) fn compact_remnant_mass(mc: f64, mt: f64, opts: &SseOptions) -> f64 {
    match opts.ns_bh_mass {
        NsBhMass::Hurley2000 => 1.17 + 0.09 * mc,
        NsBhMass::Belczynski2002 => {
            let mcx = if mc < 2.5 {
                0.161_767 * mc + 1.067_055
            } else {
                0.314_154 * mc + 0.686_088
            };
            if mc <= 5.0 {
                mcx
            } else if mc < 7.6 {
                mcx + (mc - 5.0) * (mt - mcx) / 2.6
            } else {
                mt
            }
        }
    }
}

/// Massless remnant (`kw` = 15): the star was disrupted.
fn massless_remnant() -> HrState {
    HrState {
        kw: 15,
        mt: 0.0,
        mc: 0.0,
        lum: 1.0e-10,
        r: 1.0e-10,
    }
}

/// White dwarf of type `kw` (10 He, 11 CO, 12 ONe), mass `mt`, cooling age `age`.
pub(super) fn white_dwarf(c: &GbCoeffs, kw: u8, mt: f64, age: f64, opts: &SseOptions) -> HrState {
    let xx = if kw == 10 { AHE } else { ACO };
    let lum = match opts.white_dwarf_cooling {
        WhiteDwarfCooling::Mestel => 635.0 * mt * c.zp[14] / (xx * (age + 0.1)).powf(1.4),
        WhiteDwarfCooling::ModifiedMestel => {
            if age < 9000.0 {
                300.0 * mt * c.zp[14] / (xx * (age + 0.1)).powf(1.18)
            } else {
                let fac = (9000.1 * xx).powf(5.3);
                300.0 * fac * mt * c.zp[14] / (xx * (age + 0.1)).powf(6.48)
            }
        }
    };
    let mut r = wd_radius(mt);
    if mt < 0.0005 {
        r = 0.09;
    }
    if mt < 0.000_005 {
        r = 0.009;
    }
    HrState {
        kw,
        mt,
        mc: mt,
        lum,
        r,
    }
}

/// White-dwarf radius (SSE `hrdiag`), capped at 0.1 R☉.
pub(super) fn wd_radius(mt: f64) -> f64 {
    let r = 0.0115
        * (1.482_04e-6_f64)
            .max((MCH / mt).powf(2.0 / 3.0) - (mt / MCH).powf(2.0 / 3.0))
            .sqrt();
    r.min(0.1)
}

/// Luminosity of a just-born white dwarf (age 0) used for the core of a giant.
pub(super) fn wd_luminosity_at_birth(c: &GbCoeffs, mc: f64, xx: f64, opts: &SseOptions) -> f64 {
    match opts.white_dwarf_cooling {
        WhiteDwarfCooling::Mestel => 635.0 * mc * c.zp[14] / (xx * 0.1).powf(1.4),
        WhiteDwarfCooling::ModifiedMestel => 300.0 * mc * c.zp[14] / (xx * 0.1).powf(1.18),
    }
}

/// Perturb L and R towards the core values for a small envelope (SSE `hrdiag`).
pub(super) fn perturb(mt: f64, mew: f64, lum: f64, r: f64, lx: f64, rx: f64) -> (f64, f64) {
    if mew >= 1.0 {
        return (lum, r);
    }
    let lum = lx * (lum / lx).powf(lpertf(mt, mew));
    let xx = if r <= rx { 0.0 } else { rpertf(mt, mew, r, rx) };
    (lum, rx * (r / rx).powf(xx))
}
