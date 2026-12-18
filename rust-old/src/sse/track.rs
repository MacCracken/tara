//! Port of SSE `star.f`: characteristic timescales, luminosities and
//! giant-branch parameters for a star of given initial and current mass.
//!
//! Arrays keep the Fortran 1-based numbering (index 0 is unused). Like COSMIC,
//! and unlike Hurley's original, masses above 100 M☉ are not capped.

use super::giant::{GbCoeffs, MCH, lmcgbf, mcgbf, mcgbtf, t_at_core_mass};

/// Output of SSE `star(kw, mass, mt, tm, tn, tscls, lums, GB, zpars)`.
///
/// Times are in Myr, luminosities in L☉, masses in M☉.
#[derive(Debug, Clone)]
pub(super) struct Track {
    /// Main-sequence lifetime (helium MS lifetime for naked helium stars).
    pub(super) tm: f64,
    /// Nuclear burning time: when the core mass reaches the total mass
    /// (or the maximum core mass), without further mass loss.
    pub(super) tn: f64,
    /// `tscls(1..=14)`: 1 BGB, 2 He ignition, 3 He-burning duration,
    /// 4–6 GB t(inf1), t(inf2), t(Mx), 7–9 FAGB, 10–12 SAGB, 13 first thermal
    /// pulse, 14 time at which Mc reaches Mc,max.
    pub(super) tscls: [f64; 15],
    /// `lums(1..=8)`: 1 ZAMS, 2 end MS, 3 end HG (BGB), 4 He ignition,
    /// 5 He burning (ZAHB / end of CHeB), 6 L(Mx), 7 BAGB, 8 first thermal pulse.
    pub(super) lums: [f64; 9],
    /// `GB(1..=9)`: 1 A(H), 2 A(H,He), 3 B, 4 D, 5 p, 6 q, 7 Mx, 8 A(He), 9 Mc,BGB.
    pub(super) gb: [f64; 10],
}

/// Port of SSE `star`. `kw` is the current stellar type (0–15).
pub(super) fn star(c: &GbCoeffs, kw: u8, mass: f64, mt: f64) -> Track {
    let zp = &c.zp;
    let mut t = Track {
        tm: 0.0,
        tn: 0.0,
        tscls: [0.0; 15],
        lums: [0.0; 9],
        gb: [0.0; 10],
    };
    if (7..=9).contains(&kw) {
        helium_star(&mut t, mass, mt);
        return t;
    }
    if kw >= 10 {
        t.tm = 1.0e10;
        t.tscls[1] = t.tm;
        t.tn = 1.0e10;
        return t;
    }
    let ts = &mut t.tscls;
    let lums = &mut t.lums;
    let gb = &mut t.gb;

    // MS and BGB times
    ts[1] = super::t_bgb(mass, c.z);
    t.tm = super::thook_fraction(mass, super::zeta(c.z)).max(zp[8]) * ts[1];
    // Zero- and terminal-age main-sequence luminosity
    lums[1] = super::zams_luminosity(mass, c.z);
    lums[2] = super::tms_luminosity(mass, c.z);
    // GB parameters
    gb[1] = 10.0_f64.powf((-5.7 + 0.8 * mass).min(-4.1 + 0.14 * mass).max(-4.8));
    gb[2] = 1.27e-5;
    gb[8] = 8.0e-5;
    gb[3] = (500.0 + 1.75e4 * mass.powf(0.6)).max(3.0e4);
    if mass <= 2.0 {
        gb[4] = zp[6];
        gb[5] = 6.0;
        gb[6] = 3.0;
    } else if mass < 2.5 {
        let dx = zp[6] - (0.975 * zp[6] - 0.18 * 2.5);
        gb[4] = zp[6] - dx * (mass - 2.0) / 0.5;
        gb[5] = 6.0 - (mass - 2.0) / 0.5;
        gb[6] = 3.0 - (mass - 2.0) / 0.5;
    } else {
        gb[4] = (-1.0_f64).max(0.5 * zp[6] - 0.06 * mass);
        gb[4] = gb[4].max(0.975 * zp[6] - 0.18 * mass);
        gb[5] = 5.0;
        gb[6] = 2.0;
    }
    gb[4] = 10.0_f64.powf(gb[4]);
    gb[7] = (gb[3] / gb[4]).powf(1.0 / (gb[5] - gb[6]));
    // Change in slope of the giant L–Mc relation
    lums[6] = gb[4] * gb[7].powf(gb[5]);
    // He-ignition and BAGB luminosities
    lums[4] = c.lheif(mass, zp[2]);
    lums[7] = c.lbagbf(mass, zp[2]);

    if mass < 0.1 && kw <= 1 {
        ts[2] = 1.1 * ts[1];
        ts[3] = 0.1 * ts[1];
        lums[3] = c.lbgbf(mass);
        t.tn = 1.0e10;
        return t;
    }

    // Inverse of the GB time–luminosity relation from `start` with rate `a`.
    let dt_l = |gb: &[f64; 10], a: f64, l: f64, low: bool| {
        if low {
            (1.0 / ((gb[5] - 1.0) * a * gb[4])) * (gb[4] / l).powf((gb[5] - 1.0) / gb[5])
        } else {
            (1.0 / ((gb[6] - 1.0) * a * gb[3])) * (gb[3] / l).powf((gb[6] - 1.0) / gb[6])
        }
    };

    let mut tgb = 0.0;
    if mass <= zp[3] {
        // Base of the giant branch luminosity
        lums[3] = c.lbgbf(mass);
        // GB timescales
        ts[4] = ts[1] + dt_l(gb, gb[1], lums[3], true);
        ts[6] = ts[4] - (ts[4] - ts[1]) * (lums[3] / lums[6]).powf((gb[5] - 1.0) / gb[5]);
        ts[5] = ts[6] + dt_l(gb, gb[1], lums[6], false);
        // He ignition time
        ts[2] = if lums[4] <= lums[6] {
            ts[4] - dt_l(gb, gb[1], lums[4], true)
        } else {
            ts[5] - dt_l(gb, gb[1], lums[4], false)
        };
        tgb = ts[2] - ts[1];
        if mass <= zp[2] {
            let mc1 = mcgbf(lums[4], gb, lums[6]);
            lums[5] = c.lzahbf(mass, mc1, zp[2]);
            ts[3] = c.thef(mass, mc1, zp[2]);
        } else {
            lums[5] = c.lhef(mass) * lums[4];
            ts[3] = c.thef(mass, 1.0, zp[2]) * ts[1];
        }
    } else {
        // Above Mfgb there is no GB (HG -> CHeB -> AGB): tscls(1) is the
        // time of He ignition rather than the BGB.
        ts[2] = ts[1];
        ts[3] = c.thef(mass, 1.0, zp[2]) * ts[1];
        // Luminosity at the end of CHeB, i.e. the BAGB
        lums[5] = lums[7];
        // Luminosity at the end of the HG
        lums[3] = lums[4];
    }
    // Core mass at the BGB
    gb[9] = if mass <= zp[2] {
        mcgbf(lums[3], gb, lums[6])
    } else if mass <= zp[3] {
        c.mcheif(mass, zp[2], zp[9])
    } else {
        c.mcheif(mass, zp[2], zp[10])
    };
    // FAGB time parameters
    let tbagb = ts[2] + ts[3];
    ts[7] = tbagb + dt_l(gb, gb[8], lums[7], true);
    ts[9] = ts[7] - (ts[7] - tbagb) * (lums[7] / lums[6]).powf((gb[5] - 1.0) / gb[5]);
    ts[8] = ts[9] + dt_l(gb, gb[8], lums[6], false);
    // Ltp and ttp from Mc,He at the first thermal pulse
    let mcbagb = c.mcagbf(mass);
    let mut mc1 = mcbagb;
    if (0.8..2.25).contains(&mc1) {
        // Second dredge-up at Ltp reduces Mc,He
        mc1 = 0.44 * mc1 + 0.448;
    }
    lums[8] = lmcgbf(mc1, gb);
    ts[13] = t_at_core_mass(mc1, gb[8], gb, ts[7], ts[8]);
    // SAGB time parameters
    if mc1 <= gb[7] {
        ts[10] = ts[13] + dt_l(gb, gb[2], lums[8], true);
        ts[12] = ts[10] - (ts[10] - ts[13]) * (lums[8] / lums[6]).powf((gb[5] - 1.0) / gb[5]);
        ts[11] = ts[12] + dt_l(gb, gb[2], lums[6], false);
    } else {
        ts[10] = ts[7];
        ts[12] = ts[9];
        ts[11] = ts[13] + dt_l(gb, gb[2], lums[8], false);
    }
    // When Mc,C reaches Mc,C,max on the AGB
    let mc2 = mcgbtf(tbagb, gb[8], gb, ts[7], ts[8], ts[9]);
    let mut mcmax = MCH.max(0.773 * mcbagb - 0.35).max(1.05 * mc2);
    if mcmax <= mc1 {
        ts[14] = t_at_core_mass(mcmax, gb[8], gb, ts[7], ts[8]);
    } else {
        // On the SAGB: raise mcmax for any third dredge-up
        let lambda = (0.3 + 0.001 * mass.powi(5)).min(0.9);
        mcmax = (mcmax - lambda * mc1) / (1.0 - lambda);
        ts[14] = t_at_core_mass(mcmax, gb[2], gb, ts[10], ts[11]);
    }
    ts[14] = tbagb.max(ts[14]);

    // Nuclear timescale: when Mc = Mt without further mass loss.
    let tn = if (mt - mcbagb).abs() < 1.0e-14 && kw < 5 {
        tbagb
    } else if mt > mcbagb || (mt >= mc1 && kw > 4) {
        let mc = if kw == 6 {
            let lambda = (0.3 + 0.001 * mass.powi(5)).min(0.9);
            (mt - lambda * mc1) / (1.0 - lambda)
        } else {
            mt
        };
        t_at_core_mass(mc, gb[2], gb, ts[10], ts[11])
    } else if mass > zp[3] {
        let mc1 = c.mcheif(mass, zp[2], zp[10]);
        if mt <= mc1 {
            ts[2]
        } else {
            ts[2] + ts[3] * ((mt - mc1) / (mcbagb - mc1))
        }
    } else if mass <= zp[2] {
        let mc1 = mcgbf(lums[3], gb, lums[6]);
        let mc2 = mcgbf(lums[4], gb, lums[6]);
        if mt <= mc1 {
            ts[1]
        } else if mt <= mc2 {
            t_at_core_mass(mt, gb[1], gb, ts[4], ts[5])
        } else {
            ts[2] + ts[3] * ((mt - mc2) / (mcbagb - mc2))
        }
    } else {
        let mc1 = c.mcheif(mass, zp[2], zp[9]);
        let mc2 = c.mcheif(mass, zp[2], zp[10]);
        if mt <= mc1 {
            ts[1]
        } else if mt <= mc2 {
            ts[1] + tgb * ((mt - mc1) / (mc2 - mc1))
        } else {
            ts[2] + ts[3] * ((mt - mc2) / (mcbagb - mc2))
        }
    };
    t.tn = tn.min(t.tscls[14]);
    t
}

/// Naked helium star branch of SSE `star` (`kw` = 7, 8, 9).
fn helium_star(t: &mut Track, mass: f64, mt: f64) {
    let tm = super::giant::themsf(mass);
    t.tm = tm;
    t.tscls[1] = tm;
    // Zero- and terminal-age helium MS luminosity
    t.lums[1] = super::giant::lzhef(mass);
    let am = (0.85 - 0.08 * mass).max(0.0);
    t.lums[2] = t.lums[1] * (1.0 + 0.45 + am);
    // Helium-star GB parameters
    let gb = &mut t.gb;
    gb[8] = 8.0e-5;
    gb[3] = 4.1e4;
    gb[4] = 5.5e4 / (1.0 + 0.4 * mass.powi(4));
    gb[5] = 5.0;
    gb[6] = 3.0;
    gb[7] = (gb[3] / gb[4]).powf(1.0 / (gb[5] - gb[6]));
    t.lums[6] = gb[4] * gb[7].powf(gb[5]);
    // Helium-star GB timescales
    let mc1 = mcgbf(t.lums[2], gb, t.lums[6]);
    let ts = &mut t.tscls;
    ts[4] = tm + (1.0 / ((gb[5] - 1.0) * gb[8] * gb[4])) * mc1.powf(1.0 - gb[5]);
    ts[6] = ts[4] - (ts[4] - tm) * (gb[7] / mc1).powf(1.0 - gb[5]);
    ts[5] = ts[6] + (1.0 / ((gb[6] - 1.0) * gb[8] * gb[3])) * gb[7].powf(1.0 - gb[6]);
    // When Mc = min(Mt, Mc,C,max) on the GB
    let mut mtc = mt.min(1.45 * mt - 0.31);
    if mtc <= 0.0 {
        mtc = mt;
    }
    let mcmax = mtc.min(MCH.max(0.773 * mass - 0.35));
    ts[14] = t_at_core_mass(mcmax, gb[8], gb, ts[4], ts[5]).max(tm);
    t.tn = ts[14];
}
