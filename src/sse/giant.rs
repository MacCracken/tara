//! SSE post-main-sequence fitting formulae: the giant-branch part of
//! `zcnsts.f` (the `gbp` coefficients and `zpars`) and the giant-branch,
//! core-helium-burning and naked-helium-star functions of `zfuncs.f`.
//!
//! Arrays keep the Fortran 1-based numbering (index 0 is unused) so every
//! expression can be checked line by line against Hurley's source.

use super::tables::{XG, XH};

/// Fortran `xg(i)`.
#[inline]
fn xg(i: usize) -> f64 {
    XG[i - 1]
}

/// Fortran `xh(i)`.
#[inline]
fn xh(i: usize) -> f64 {
    XH[i - 1]
}

/// Chandrasekhar mass used throughout SSE (M☉).
pub(super) const MCH: f64 = 1.44;

/// `zpars(7)` polynomial coefficients from `zcnsts.f`.
const ZPARS7: [f64; 5] = [
    3.040_581e-1,
    8.049_509e-2,
    8.967_485e-2,
    8.780_198e-2,
    2.219_170e-2,
];

/// Metallicity-dependent giant-branch coefficients (SSE `gbp` and `zpars`).
#[derive(Debug, Clone)]
pub(super) struct GbCoeffs {
    /// Metallicity, clamped to the fit range \[0.0001, 0.03\].
    pub(super) z: f64,
    /// `gbp(1..=77)`; index 0 unused.
    a: [f64; 78],
    /// `zpars(1..=14)`; index 0 unused.
    pub(super) zp: [f64; 15],
}

impl GbCoeffs {
    /// Port of the giant-branch part of SSE `zcnsts(z, zpars)`.
    pub(super) fn new(z: f64) -> Self {
        let z = z.clamp(0.0001, 0.03);
        let lzs = (z / super::Z_SUN).log10();
        let lz = z.log10();
        let lzd = lzs + 1.0;
        // Horner evaluation of xg(i) + lzs*(xg(i+1) + ...) over n terms.
        let pg = |i: usize, n: usize| (0..n).rev().fold(0.0, |acc, k| acc * lzs + xg(i + k));
        let ph = |i: usize, n: usize| (0..n).rev().fold(0.0, |acc, k| acc * lzs + xh(i + k));

        let mut zp = [0.0; 15];
        zp[1] = super::mhook(lzs);
        zp[2] = 1.995 + lzs * (0.25 + lzs * 0.087);
        zp[3] = 16.5 * z.powf(0.06) / (1.0 + (1.0e-4 / z).powf(1.27));
        zp[4] = (6.110_44 + 1.021_67 * lzs).max(5.0);
        zp[5] = zp[4] + 1.8;
        zp[6] = 5.37 + lzs * 0.135;
        zp[7] = (0..5).rev().fold(0.0, |acc, k| acc * lzs + ZPARS7[k]);
        zp[8] = super::tms_floor_fraction(z);

        let mut a = [0.0; 78];
        // Lbgb
        a[1] = pg(1, 4);
        a[2] = pg(5, 4);
        a[3] = pg(9, 4);
        a[4] = pg(13, 4);
        a[5] = pg(17, 3);
        a[6] = pg(20, 3);
        a[3] = a[3].powf(a[6]);
        a[7] = xg(23);
        a[8] = xg(24);
        // Lbagb (gbp(16) finished below)
        a[9] = pg(25, 3);
        a[10] = pg(28, 3);
        a[11] = 15.0;
        a[12] = pg(31, 4);
        a[13] = pg(35, 4);
        a[14] = pg(39, 4);
        a[15] = pg(43, 2);
        a[12] = a[12].powf(a[15]);
        a[14] = a[14].powf(a[15]);
        a[16] = 1.0;
        // Rgb
        a[17] = 10.0_f64.powf(-4.6739 - 0.9394 * lz);
        a[17] = a[17].max(-0.041_67 + 55.67 * z);
        a[17] = a[17].min(0.4771 - 9329.21 * z.powf(2.94));
        a[18] = (0.397 + lzs * (0.288_26 + 0.5293 * lzs)).min(0.54);
        a[19] = 10.0_f64.powf((-2.2794 - lz * (1.5175 + 0.254 * lz)).max(-0.1451));
        if z > 0.004 {
            a[19] = a[19].max(0.7307 + 14_265.1 * z.powf(3.395));
        }
        a[20] = pg(45, 6);
        a[21] = pg(51, 5);
        a[22] = pg(56, 6);
        a[23] = pg(62, 5);
        // Ragb
        a[24] = (0.991_64 - 743.123 * z.powf(2.83)).min(1.0422 + lzs * (0.131_56 + 0.045 * lzs));
        a[25] = pg(67, 6);
        a[26] = pg(73, 5);
        a[27] = pg(78, 6);
        a[28] = pg(84, 5);
        a[29] = pg(89, 6);
        a[30] = pg(95, 6);
        let m1 = zp[2] - 0.2;
        a[31] = a[29] + a[30] * m1;
        a[32] = (a[25] / zp[2].powf(a[26])).min(a[27] / zp[2].powf(a[28]));
        // Mchei
        a[33] = xg(101).powi(4);
        a[34] = xg(102) * 4.0;
        // Mcagb
        a[35] = pg(103, 4).powi(4);
        a[36] = pg(107, 4) * 4.0;
        a[37] = pg(111, 2).powi(4);
        // Lhei (gbp(41) finished below)
        a[38] = ph(1, 2);
        a[39] = ph(3, 2);
        a[40] = xh(5);
        a[41] = -1.0;
        a[42] = ph(6, 3).powi(2);
        a[43] = ph(9, 3);
        a[44] = ph(12, 3).powi(2);
        // Lhe
        a[45] = ph(15, 3);
        a[46] = if lzs > -1.0 {
            1.0 - xh(19) * (lzs + 1.0).powf(xh(18))
        } else {
            1.0
        };
        a[47] = ph(20, 3);
        a[48] = ph(23, 3);
        a[45] = a[45].powf(a[48]);
        a[47] = a[47].powf(a[48]);
        a[46] = a[46] / zp[3].powf(0.1) + (a[46] * a[47] - a[45]) / zp[3].powf(a[48] + 0.1);
        // Rmin
        a[49] = ph(26, 4);
        a[50] = ph(30, 4);
        a[51] = ph(34, 4);
        a[52] = 5.0 + xh(38) * z.powf(xh(39));
        a[53] = ph(40, 4);
        a[49] = a[49].powf(a[53]);
        a[51] = a[51].powf(2.0 * a[53]);
        // The (gbp(57) finished below)
        a[54] = ph(44, 4);
        a[55] = ph(48, 3).max(1.0);
        a[56] = xh(51);
        a[57] = -1.0;
        a[58] = ph(52, 4);
        a[59] = ph(56, 4);
        a[60] = ph(60, 4);
        a[61] = ph(64, 2);
        a[58] = a[58].powf(a[61]);
        a[60] = a[60].powi(5);
        // Tbl (gbp(66) finished below)
        let dum1 = zp[2] / zp[3];
        a[62] = -ph(66, 2) * dum1.log10();
        a[63] = xh(68);
        a[64] = if lzd > 0.0 {
            1.0 - lzd * (xh(69) + lzd * (xh(70) + lzd * xh(71)))
        } else {
            1.0
        };
        a[65] = 1.0 - a[64] * dum1.powf(a[63]);
        a[66] = 1.0 - lzd * (xh(77) + lzd * (xh(78) + lzd * xh(79)));
        a[67] = ph(72, 4);
        a[68] = xh(76);
        // Lzahb (gbp(74) finished below)
        a[69] = ph(80, 3);
        a[70] = ph(83, 3);
        a[71] = 15.0;
        a[72] = xh(86);
        a[73] = xh(87);
        // Rzahb
        a[75] = ph(88, 4);
        a[76] = ph(92, 4);
        a[77] = ph(96, 4);

        let mut c = Self { z, a, zp };

        // Finish the coefficients that enforce continuity at Mhef / Mfgb.
        let mhefl = 0.0;
        c.a[16] = c.lbagbf(c.zp[2], mhefl);
        let lhefl = c.lheif(c.zp[2], mhefl);
        c.a[41] = (c.a[38] * c.zp[2].powf(c.a[39]) - lhefl) / ((c.zp[2] * c.a[40]).exp() * lhefl);
        let thefl = c.thef(c.zp[2], 0.0, mhefl) * super::t_bgb(c.zp[2], z);
        c.a[57] = (thefl - c.a[54]) / (c.a[54] * (c.a[56] * c.zp[2]).exp());
        let rb = c.ragbf(c.zp[3], c.lheif(c.zp[3], c.zp[2]), mhefl);
        let rr = (1.0 - c.rminf(c.zp[3]) / rb).max(1.0e-12);
        c.a[66] /= c.zp[3].powf(c.a[67]) * rr.powf(c.a[68]);
        c.a[74] = lhefl * c.lhef(c.zp[2]);

        // zpars(9), zpars(10): core masses at the BGB and at He ignition for M = Mhef.
        let t = super::track::star(&c, 0, c.zp[2], c.zp[2]);
        c.zp[9] = mcgbf(t.lums[3], &t.gb, t.lums[6]);
        c.zp[10] = mcgbf(t.lums[4], &t.gb, t.lums[6]);
        c.zp[11] = 0.76 - 3.0 * z;
        c.zp[12] = 0.24 + 2.0 * z;
        c.zp[13] = c.rminf(c.zp[2]) / c.rgbf(c.zp[2], c.lzahbf(c.zp[2], c.zp[9], c.zp[2]));
        c.zp[14] = z.powf(0.4);
        c
    }

    /// Luminosity at the base of the giant branch (SSE `lbgbf`).
    pub(super) fn lbgbf(&self, m: f64) -> f64 {
        let a = &self.a;
        (a[1] * m.powf(a[5]) + a[2] * m.powf(a[8])) / (a[3] + a[4] * m.powf(a[7]) + m.powf(a[6]))
    }

    /// Luminosity at the base of the AGB (SSE `lbagbf`).
    pub(super) fn lbagbf(&self, m: f64, mhefl: f64) -> f64 {
        let a = &self.a;
        let a4 = (a[9] * mhefl.powf(a[10]) - a[16]) / ((mhefl * a[11]).exp() * a[16]);
        if m < mhefl {
            a[9] * m.powf(a[10]) / (1.0 + a4 * (m * a[11]).exp())
        } else {
            (a[12] + a[13] * m.powf(a[15] + 1.8)) / (a[14] + m.powf(a[15]))
        }
    }

    /// Giant-branch radius (SSE `rgbf`).
    pub(super) fn rgbf(&self, m: f64, lum: f64) -> f64 {
        let a = &self.a;
        let a1 = (a[20] / m.powf(a[21])).min(a[22] / m.powf(a[23]));
        a1 * (lum.powf(a[18]) + a[17] * lum.powf(a[19]))
    }

    /// AGB radius (SSE `ragbf`).
    pub(super) fn ragbf(&self, m: f64, lum: f64, mhelf: f64) -> f64 {
        let a = &self.a;
        let m1 = mhelf - 0.2;
        let xx = if m >= mhelf {
            a[24]
        } else if m >= m1 {
            1.0 + 5.0 * (a[24] - 1.0) * (m - m1)
        } else {
            1.0
        };
        let a4 = xx * a[19];
        let a1 = if m <= m1 {
            a[29] + a[30] * m
        } else if m >= mhelf {
            (a[25] / m.powf(a[26])).min(a[27] / m.powf(a[28]))
        } else {
            a[31] + 5.0 * (a[32] - a[31]) * (m - m1)
        };
        a1 * (lum.powf(a[18]) + a[17] * lum.powf(a4))
    }

    /// Core mass at the BGB or at He ignition for IM/HM stars (SSE `mcheif`).
    pub(super) fn mcheif(&self, m: f64, mhefl: f64, mchefl: f64) -> f64 {
        let a = &self.a;
        let mcbagb = self.mcagbf(m);
        let a3 = mchefl.powi(4) - a[33] * mhefl.powf(a[34]);
        (0.95 * mcbagb).min((a3 + a[33] * m.powf(a[34])).powf(0.25))
    }

    /// Core mass at the base of the AGB (SSE `mcagbf`).
    pub(super) fn mcagbf(&self, m: f64) -> f64 {
        let a = &self.a;
        (a[37] + a[35] * m.powf(a[36])).powf(0.25)
    }

    /// Helium-ignition luminosity (SSE `lHeIf`).
    pub(super) fn lheif(&self, m: f64, mhefl: f64) -> f64 {
        let a = &self.a;
        if m < mhefl {
            a[38] * m.powf(a[39]) / (1.0 + a[41] * (m * a[40]).exp())
        } else {
            (a[42] + a[43] * m.powf(3.8)) / (a[44] + m * m)
        }
    }

    /// Ratio of minimum core-He-burning luminosity to L_HeI (SSE `lHef`).
    pub(super) fn lhef(&self, m: f64) -> f64 {
        let a = &self.a;
        (a[45] + a[46] * m.powf(a[48] + 0.1)) / (a[47] + m.powf(a[48]))
    }

    /// Minimum radius during core helium burning (SSE `rminf`).
    pub(super) fn rminf(&self, m: f64) -> f64 {
        let a = &self.a;
        let mx = m.powf(a[53]);
        (a[49] * m + (a[50] * m).powf(a[52]) * mx) / (a[51] + mx)
    }

    /// Core-helium-burning lifetime; relative to t_BGB for IM/HM stars (SSE `tHef`).
    pub(super) fn thef(&self, m: f64, mc: f64, mhefl: f64) -> f64 {
        let a = &self.a;
        if m <= mhefl {
            let mm = ((mhefl - m) / (mhefl - mc)).max(1.0e-12);
            (a[54] + (themsf(mc) - a[54]) * mm.powf(a[55])) * (1.0 + a[57] * (m * a[56]).exp())
        } else {
            let mm = m.powi(5);
            (a[58] * m.powf(a[61]) + a[59] * mm) / (a[60] + mm)
        }
    }

    /// Blue-loop fraction of the core-helium-burning lifetime (SSE `tblf`).
    pub(super) fn tblf(&self, m: f64, mhefl: f64, mfgb: f64) -> f64 {
        let a = &self.a;
        let mr = mhefl / mfgb;
        let t = if m <= mfgb {
            let m1 = m / mfgb;
            let m2 = (m1.log10() / mr.log10()).max(1.0e-12);
            a[64] * m1.powf(a[63]) + a[65] * m2.powf(a[62])
        } else {
            let r1 =
                (1.0 - self.rminf(m) / self.ragbf(m, self.lheif(m, mhefl), mhefl)).max(1.0e-12);
            a[66] * m.powf(a[67]) * r1.powf(a[68])
        };
        let t = t.clamp(0.0, 1.0);
        if t < 1.0e-10 { 0.0 } else { t }
    }

    /// Zero-age horizontal-branch luminosity for LM stars (SSE `lzahbf`).
    pub(super) fn lzahbf(&self, m: f64, mc: f64, mhefl: f64) -> f64 {
        let a = &self.a;
        let a5 = lzhef(mc);
        let a4 = (a[69] + a5 - a[74]) / ((a[74] - a5) * (a[71] * mhefl).exp());
        let mm = ((m - mc) / (mhefl - mc)).max(1.0e-12);
        a5 + (1.0 + a[72]) * a[69] * mm.powf(a[70])
            / ((1.0 + a[72] * mm.powf(a[73])) * (1.0 + a4 * (m * a[71]).exp()))
    }

    /// Zero-age horizontal-branch radius for LM stars (SSE `rzahbf`).
    pub(super) fn rzahbf(&self, m: f64, mc: f64, mhefl: f64) -> f64 {
        let a = &self.a;
        let rx = rzhef(mc);
        let ry = self.rgbf(m, self.lzahbf(m, mc, mhefl));
        let mm = ((m - mc) / (mhefl - mc)).max(1.0e-12);
        let f = (1.0 + a[76]) * mm.powf(a[75]) / (1.0 + a[76] * mm.powf(a[77]));
        (1.0 - f) * rx + f * ry
    }
}

/// Core mass at the end of the MS as a fraction of the BGB core mass (SSE `mctmsf`).
pub(super) fn mctmsf(m: f64) -> f64 {
    let m525 = m.powf(21.0 / 4.0);
    (1.586 + m525) / (2.434 + 1.02 * m525)
}

/// Core mass from time on a GB/AGB/naked-He track (SSE `mcgbtf`).
///
/// `gb` holds `GB(1..=9)` with index 0 unused; `a` is the hydrogen/helium
/// rate constant for the track.
pub(super) fn mcgbtf(t: f64, a: f64, gb: &[f64; 10], tinf1: f64, tinf2: f64, tx: f64) -> f64 {
    if t <= tx {
        ((gb[5] - 1.0) * a * gb[4] * (tinf1 - t)).powf(1.0 / (1.0 - gb[5]))
    } else {
        ((gb[6] - 1.0) * a * gb[3] * (tinf2 - t)).powf(1.0 / (1.0 - gb[6]))
    }
}

/// Luminosity from time on a GB/AGB/naked-He track (SSE `lgbtf`).
pub(super) fn lgbtf(t: f64, a: f64, gb: &[f64; 10], tinf1: f64, tinf2: f64, tx: f64) -> f64 {
    if t <= tx {
        gb[4] * ((gb[5] - 1.0) * a * gb[4] * (tinf1 - t)).powf(gb[5] / (1.0 - gb[5]))
    } else {
        gb[3] * ((gb[6] - 1.0) * a * gb[3] * (tinf2 - t)).powf(gb[6] / (1.0 - gb[6]))
    }
}

/// Core mass from luminosity on the GB/AGB/naked-He track (SSE `mcgbf`).
pub(super) fn mcgbf(lum: f64, gb: &[f64; 10], lx: f64) -> f64 {
    if lum <= lx {
        (lum / gb[4]).powf(1.0 / gb[5])
    } else {
        (lum / gb[3]).powf(1.0 / gb[6])
    }
}

/// Luminosity from core mass on the GB/AGB/naked-He track (SSE `lmcgbf`).
pub(super) fn lmcgbf(mc: f64, gb: &[f64; 10]) -> f64 {
    if mc <= gb[7] {
        gb[4] * mc.powf(gb[5])
    } else {
        gb[3] * mc.powf(gb[6])
    }
}

/// Time at which the core mass on a track reaches `mc` (inverse of [`mcgbtf`]).
///
/// This is the expression SSE `star` uses for `tscls(13)`, `tscls(14)` and `tn`.
pub(super) fn t_at_core_mass(mc: f64, a: f64, gb: &[f64; 10], tinf1: f64, tinf2: f64) -> f64 {
    if mc <= gb[7] {
        tinf1 - (1.0 / ((gb[5] - 1.0) * a * gb[4])) * mc.powf(1.0 - gb[5])
    } else {
        tinf2 - (1.0 / ((gb[6] - 1.0) * a * gb[3])) * mc.powf(1.0 - gb[6])
    }
}

/// Naked helium star zero-age luminosity (SSE `lzhef`).
pub(super) fn lzhef(m: f64) -> f64 {
    let m15 = m * m.sqrt();
    1.5262e4 * m.powf(41.0 / 4.0) / (0.0469 + m.powi(6) * (31.18 + m15 * (29.54 + m15)))
}

/// Naked helium star zero-age radius (SSE `rzhef`).
pub(super) fn rzhef(m: f64) -> f64 {
    0.2391 * m.powf(4.6) / (0.0065 + (0.162 + m) * m.powi(3))
}

/// Naked helium star main-sequence lifetime in Myr (SSE `themsf`).
pub(super) fn themsf(m: f64) -> f64 {
    (0.4129 + 18.81 * m.powi(4) + 1.853 * m.powi(6)) / m.powf(13.0 / 2.0)
}

/// Naked helium star Hertzsprung-gap radius (SSE `rhehgf`).
pub(super) fn rhehgf(m: f64, lum: f64, rx: f64, lx: f64) -> f64 {
    let cm = 2.0e-3 * m.powf(5.0 / 2.0) / (2.0 + m.powi(5));
    rx * (lum / lx).powf(0.2) + 0.02 * ((cm * lum).exp() - (cm * lx).exp())
}

/// Naked helium star giant-branch radius (SSE `rhegbf`).
pub(super) fn rhegbf(lum: f64) -> f64 {
    0.08 * lum.powf(3.0 / 4.0)
}

/// Exponent that perturbs luminosity for a small envelope (SSE `lpertf`).
pub(super) fn lpertf(m: f64, mew: f64) -> f64 {
    let b = 0.002 * (2.5 / m).max(1.0);
    let c = 3.0;
    ((1.0 + b.powf(c)) * (mew / b).powf(c)) / (1.0 + (mew / b).powf(c))
}

/// Exponent that perturbs radius for a small envelope (SSE `rpertf`).
pub(super) fn rpertf(m: f64, mew: f64, r: f64, rc: f64) -> f64 {
    if mew <= 0.0 {
        return 0.0;
    }
    let a = 0.1;
    let b = 0.006 * (2.5 / m).max(1.0);
    let c = 3.0;
    let q = (r / rc).ln();
    let facmax = -14.0 / mew.log10();
    let fac = (a / q).min(facmax);
    ((1.0 + b.powf(c)) * (mew / b).powf(c) * mew.powf(fac)) / (1.0 + (mew / b).powf(c))
}
