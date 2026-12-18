"""sse/giant.rs: the giant-branch part of `zcnsts.f`, and the GB / CHeB / AGB / naked-helium functions of `zfuncs.f`.

Arrays keep the Fortran's 1-based numbering; index 0 is unused (D11)."""
import rustsrc

from . import sse
from .num import clamp, div, exp, ln, log10, max_, min_, powf, powi, sqrt

_K = {n: v for n, _, _, v, _ in rustsrc.consts("sse/giant.rs") + rustsrc.consts("sse/tables.rs")}
MCH, ZPARS7, XG, XH = _K["MCH"], _K["ZPARS7"], _K["XG"], _K["XH"]


def xg(i): return XG[i - 1]
def xh(i): return XH[i - 1]


class GbCoeffs:
    """`gbp(1..=77)` as `a`, `zpars(1..=14)` as `zp`, and the clamped Z."""

    __slots__ = ("z", "a", "zp")

    def __init__(self, z):
        new(self, z)

    def lbgbf(self, m):
        a = self.a
        return (a[1] * powf(m, a[5]) + a[2] * powf(m, a[8])) / (a[3] + a[4] * powf(m, a[7]) + powf(m, a[6]))

    def lbagbf(self, m, mhefl):
        a = self.a
        a4 = (a[9] * powf(mhefl, a[10]) - a[16]) / (exp(mhefl * a[11]) * a[16])
        if m < mhefl:
            return a[9] * powf(m, a[10]) / (1.0 + a4 * exp(m * a[11]))
        return (a[12] + a[13] * powf(m, a[15] + 1.8)) / (a[14] + powf(m, a[15]))

    def rgbf(self, m, lum):
        a = self.a
        a1 = min_(a[20] / powf(m, a[21]), a[22] / powf(m, a[23]))
        return a1 * (powf(lum, a[18]) + a[17] * powf(lum, a[19]))

    def ragbf(self, m, lum, mhelf):
        a = self.a
        m1 = mhelf - 0.2
        if m >= mhelf:
            xx = a[24]
        elif m >= m1:
            xx = 1.0 + 5.0 * (a[24] - 1.0) * (m - m1)
        else:
            xx = 1.0
        a4 = xx * a[19]
        if m <= m1:
            a1 = a[29] + a[30] * m
        elif m >= mhelf:
            a1 = min_(a[25] / powf(m, a[26]), a[27] / powf(m, a[28]))
        else:
            a1 = a[31] + 5.0 * (a[32] - a[31]) * (m - m1)
        return a1 * (powf(lum, a[18]) + a[17] * powf(lum, a4))

    def mcheif(self, m, mhefl, mchefl):
        a = self.a
        mcbagb = self.mcagbf(m)
        a3 = powi(mchefl, 4) - a[33] * powf(mhefl, a[34])
        return min_(0.95 * mcbagb, powf(a3 + a[33] * powf(m, a[34]), 0.25))

    def mcagbf(self, m):
        a = self.a
        return powf(a[37] + a[35] * powf(m, a[36]), 0.25)

    def lheif(self, m, mhefl):
        a = self.a
        if m < mhefl:
            return a[38] * powf(m, a[39]) / (1.0 + a[41] * exp(m * a[40]))
        return (a[42] + a[43] * powf(m, 3.8)) / (a[44] + m * m)

    def lhef(self, m):
        a = self.a
        return (a[45] + a[46] * powf(m, a[48] + 0.1)) / (a[47] + powf(m, a[48]))

    def rminf(self, m):
        a = self.a
        mx = powf(m, a[53])
        return (a[49] * m + powf(a[50] * m, a[52]) * mx) / (a[51] + mx)

    def thef(self, m, mc, mhefl):
        a = self.a
        if m <= mhefl:
            mm = max_(div(mhefl - m, mhefl - mc), 1.0e-12)
            return (a[54] + (themsf(mc) - a[54]) * powf(mm, a[55])) * (1.0 + a[57] * exp(m * a[56]))
        mm = powi(m, 5)
        return (a[58] * powf(m, a[61]) + a[59] * mm) / (a[60] + mm)

    def tblf(self, m, mhefl, mfgb):
        a = self.a
        mr = mhefl / mfgb
        if m <= mfgb:
            m1 = m / mfgb
            m2 = max_(log10(m1) / log10(mr), 1.0e-12)
            t = a[64] * powf(m1, a[63]) + a[65] * powf(m2, a[62])
        else:
            r1 = max_(1.0 - self.rminf(m) / self.ragbf(m, self.lheif(m, mhefl), mhefl), 1.0e-12)
            t = a[66] * powf(m, a[67]) * powf(r1, a[68])
        t = clamp(t, 0.0, 1.0)
        return 0.0 if t < 1.0e-10 else t

    def lzahbf(self, m, mc, mhefl):
        a = self.a
        a5 = lzhef(mc)
        a4 = (a[69] + a5 - a[74]) / ((a[74] - a5) * exp(a[71] * mhefl))
        mm = max_(div(m - mc, mhefl - mc), 1.0e-12)
        return a5 + (1.0 + a[72]) * a[69] * powf(mm, a[70]) \
            / ((1.0 + a[72] * powf(mm, a[73])) * (1.0 + a4 * exp(m * a[71])))

    def rzahbf(self, m, mc, mhefl):
        a = self.a
        rx = rzhef(mc)
        ry = self.rgbf(m, self.lzahbf(m, mc, mhefl))
        mm = max_(div(m - mc, mhefl - mc), 1.0e-12)
        f = (1.0 + a[76]) * powf(mm, a[75]) / (1.0 + a[76] * powf(mm, a[77]))
        return (1.0 - f) * rx + f * ry


def new(c, z):
    """`GbCoeffs::new`: the giant-branch part of SSE `zcnsts(z, zpars)`, into `c`."""
    from . import track
    z = clamp(z, 0.0001, 0.03)
    lzs = log10(z / sse.Z_SUN)
    lz = log10(z)
    lzd = lzs + 1.0

    def horner(cell, n):
        acc = 0.0
        for k in reversed(range(n)):
            acc = acc * lzs + cell(k)
        return acc

    def pg(i, n): return horner(lambda k: xg(i + k), n)
    def ph(i, n): return horner(lambda k: xh(i + k), n)

    zp = [0.0] * 15
    zp[1] = sse.mhook(lzs)
    zp[2] = 1.995 + lzs * (0.25 + lzs * 0.087)
    zp[3] = 16.5 * powf(z, 0.06) / (1.0 + powf(1.0e-4 / z, 1.27))
    zp[4] = max_(6.11044 + 1.02167 * lzs, 5.0)
    zp[5] = zp[4] + 1.8
    zp[6] = 5.37 + lzs * 0.135
    zp[7] = horner(lambda k: ZPARS7[k], 5)
    zp[8] = sse.tms_floor_fraction(z)

    a = [0.0] * 78
    # Lbgb
    a[1] = pg(1, 4)
    a[2] = pg(5, 4)
    a[3] = pg(9, 4)
    a[4] = pg(13, 4)
    a[5] = pg(17, 3)
    a[6] = pg(20, 3)
    a[3] = powf(a[3], a[6])
    a[7] = xg(23)
    a[8] = xg(24)
    # Lbagb (gbp(16) finished below)
    a[9] = pg(25, 3)
    a[10] = pg(28, 3)
    a[11] = 15.0
    a[12] = pg(31, 4)
    a[13] = pg(35, 4)
    a[14] = pg(39, 4)
    a[15] = pg(43, 2)
    a[12] = powf(a[12], a[15])
    a[14] = powf(a[14], a[15])
    a[16] = 1.0
    # Rgb
    a[17] = powf(10.0, -4.6739 - 0.9394 * lz)
    a[17] = max_(a[17], -0.04167 + 55.67 * z)
    a[17] = min_(a[17], 0.4771 - 9329.21 * powf(z, 2.94))
    a[18] = min_(0.397 + lzs * (0.28826 + 0.5293 * lzs), 0.54)
    a[19] = powf(10.0, max_(-2.2794 - lz * (1.5175 + 0.254 * lz), -0.1451))
    if z > 0.004:
        a[19] = max_(a[19], 0.7307 + 14265.1 * powf(z, 3.395))
    a[20] = pg(45, 6)
    a[21] = pg(51, 5)
    a[22] = pg(56, 6)
    a[23] = pg(62, 5)
    # Ragb
    a[24] = min_(0.99164 - 743.123 * powf(z, 2.83), 1.0422 + lzs * (0.13156 + 0.045 * lzs))
    a[25] = pg(67, 6)
    a[26] = pg(73, 5)
    a[27] = pg(78, 6)
    a[28] = pg(84, 5)
    a[29] = pg(89, 6)
    a[30] = pg(95, 6)
    m1 = zp[2] - 0.2
    a[31] = a[29] + a[30] * m1
    a[32] = min_(a[25] / powf(zp[2], a[26]), a[27] / powf(zp[2], a[28]))
    # Mchei
    a[33] = powi(xg(101), 4)
    a[34] = xg(102) * 4.0
    # Mcagb
    a[35] = powi(pg(103, 4), 4)
    a[36] = pg(107, 4) * 4.0
    a[37] = powi(pg(111, 2), 4)
    # Lhei (gbp(41) finished below)
    a[38] = ph(1, 2)
    a[39] = ph(3, 2)
    a[40] = xh(5)
    a[41] = -1.0
    a[42] = powi(ph(6, 3), 2)
    a[43] = ph(9, 3)
    a[44] = powi(ph(12, 3), 2)
    # Lhe
    a[45] = ph(15, 3)
    a[46] = 1.0 - xh(19) * powf(lzs + 1.0, xh(18)) if lzs > -1.0 else 1.0
    a[47] = ph(20, 3)
    a[48] = ph(23, 3)
    a[45] = powf(a[45], a[48])
    a[47] = powf(a[47], a[48])
    a[46] = a[46] / powf(zp[3], 0.1) + (a[46] * a[47] - a[45]) / powf(zp[3], a[48] + 0.1)
    # Rmin
    a[49] = ph(26, 4)
    a[50] = ph(30, 4)
    a[51] = ph(34, 4)
    a[52] = 5.0 + xh(38) * powf(z, xh(39))
    a[53] = ph(40, 4)
    a[49] = powf(a[49], a[53])
    a[51] = powf(a[51], 2.0 * a[53])
    # The (gbp(57) finished below)
    a[54] = ph(44, 4)
    a[55] = max_(ph(48, 3), 1.0)
    a[56] = xh(51)
    a[57] = -1.0
    a[58] = ph(52, 4)
    a[59] = ph(56, 4)
    a[60] = ph(60, 4)
    a[61] = ph(64, 2)
    a[58] = powf(a[58], a[61])
    a[60] = powi(a[60], 5)
    # Tbl (gbp(66) finished below)
    dum1 = zp[2] / zp[3]
    a[62] = -ph(66, 2) * log10(dum1)
    a[63] = xh(68)
    a[64] = 1.0 - lzd * (xh(69) + lzd * (xh(70) + lzd * xh(71))) if lzd > 0.0 else 1.0
    a[65] = 1.0 - a[64] * powf(dum1, a[63])
    a[66] = 1.0 - lzd * (xh(77) + lzd * (xh(78) + lzd * xh(79)))
    a[67] = ph(72, 4)
    a[68] = xh(76)
    # Lzahb (gbp(74) finished below)
    a[69] = ph(80, 3)
    a[70] = ph(83, 3)
    a[71] = 15.0
    a[72] = xh(86)
    a[73] = xh(87)
    # Rzahb
    a[75] = ph(88, 4)
    a[76] = ph(92, 4)
    a[77] = ph(96, 4)

    c.z, c.a, c.zp = z, a, zp

    # Finish the coefficients that enforce continuity at Mhef / Mfgb.
    mhefl = 0.0
    a[16] = c.lbagbf(zp[2], mhefl)
    lhefl = c.lheif(zp[2], mhefl)
    a[41] = (a[38] * powf(zp[2], a[39]) - lhefl) / (exp(zp[2] * a[40]) * lhefl)
    thefl = c.thef(zp[2], 0.0, mhefl) * sse.t_bgb(zp[2], z)
    a[57] = (thefl - a[54]) / (a[54] * exp(a[56] * zp[2]))
    rb = c.ragbf(zp[3], c.lheif(zp[3], zp[2]), mhefl)
    rr = max_(1.0 - c.rminf(zp[3]) / rb, 1.0e-12)
    a[66] /= powf(zp[3], a[67]) * powf(rr, a[68])
    a[74] = lhefl * c.lhef(zp[2])

    # zpars(9), zpars(10): core masses at the BGB and at He ignition for M = Mhef.
    t = track.star(c, 0, zp[2], zp[2])
    zp[9] = mcgbf(t.lums[3], t.gb, t.lums[6])
    zp[10] = mcgbf(t.lums[4], t.gb, t.lums[6])
    zp[11] = 0.76 - 3.0 * z
    zp[12] = 0.24 + 2.0 * z
    zp[13] = c.rminf(zp[2]) / c.rgbf(zp[2], c.lzahbf(zp[2], zp[9], zp[2]))
    zp[14] = powf(z, 0.4)


def mctmsf(m):
    m525 = powf(m, 21.0 / 4.0)
    return (1.586 + m525) / (2.434 + 1.02 * m525)


def mcgbtf(t, a, gb, tinf1, tinf2, tx):
    if t <= tx:
        return powf((gb[5] - 1.0) * a * gb[4] * (tinf1 - t), 1.0 / (1.0 - gb[5]))
    return powf((gb[6] - 1.0) * a * gb[3] * (tinf2 - t), 1.0 / (1.0 - gb[6]))


def lgbtf(t, a, gb, tinf1, tinf2, tx):
    if t <= tx:
        return gb[4] * powf((gb[5] - 1.0) * a * gb[4] * (tinf1 - t), gb[5] / (1.0 - gb[5]))
    return gb[3] * powf((gb[6] - 1.0) * a * gb[3] * (tinf2 - t), gb[6] / (1.0 - gb[6]))


def mcgbf(lum, gb, lx):
    if lum <= lx:
        return powf(lum / gb[4], 1.0 / gb[5])
    return powf(lum / gb[3], 1.0 / gb[6])


def lmcgbf(mc, gb):
    if mc <= gb[7]:
        return gb[4] * powf(mc, gb[5])
    return gb[3] * powf(mc, gb[6])


def t_at_core_mass(mc, a, gb, tinf1, tinf2):
    if mc <= gb[7]:
        return tinf1 - div(1.0, (gb[5] - 1.0) * a * gb[4]) * powf(mc, 1.0 - gb[5])
    return tinf2 - div(1.0, (gb[6] - 1.0) * a * gb[3]) * powf(mc, 1.0 - gb[6])


def lzhef(m):
    m15 = m * sqrt(m)
    return 1.5262e4 * powf(m, 41.0 / 4.0) / (0.0469 + powi(m, 6) * (31.18 + m15 * (29.54 + m15)))


def rzhef(m):
    return 0.2391 * powf(m, 4.6) / (0.0065 + (0.162 + m) * powi(m, 3))


def themsf(m):
    return div(0.4129 + 18.81 * powi(m, 4) + 1.853 * powi(m, 6), powf(m, 13.0 / 2.0))


def rhehgf(m, lum, rx, lx):
    cm = 2.0e-3 * powf(m, 5.0 / 2.0) / (2.0 + powi(m, 5))
    return rx * powf(lum / lx, 0.2) + 0.02 * (exp(cm * lum) - exp(cm * lx))


def rhegbf(lum):
    return 0.08 * powf(lum, 3.0 / 4.0)


def lpertf(m, mew):
    b = 0.002 * max_(2.5 / m, 1.0)
    c = 3.0
    return ((1.0 + powf(b, c)) * powf(mew / b, c)) / (1.0 + powf(mew / b, c))


def rpertf(m, mew, r, rc):
    if mew <= 0.0:
        return 0.0
    a = 0.1
    b = 0.006 * max_(2.5 / m, 1.0)
    c = 3.0
    q = ln(r / rc)
    facmax = div(-14.0, log10(mew))
    fac = min_(div(a, q), facmax)
    return ((1.0 + powf(b, c)) * powf(mew / b, c) * powf(mew, fac)) / (1.0 + powf(mew / b, c))
