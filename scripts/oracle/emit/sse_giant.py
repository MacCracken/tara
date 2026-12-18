"""The argument grids of sse/giant.rs and sse/track.rs (port plan §7, M4), and how their rows spell the two records they pass
around: a `GbCoeffs` goes in as the metallicity it is made from, the `gb` array of a track as its nine cells, and both come out
whole, in the Fortran's numbering from 1.
"""
import functools
import itertools
import math
import random

from emit.sse import INF, MASSES, NAN, SPECIAL, Z_EDGES, ZS, near, ten
from model import giant, num, track

# The cells of a record that comes out of a row, as the port's structs order them.
CELLS = {"GbCoeffs": ["z", *(f"a_{k}" for k in range(1, 78)), *(f"zp_{k}" for k in range(1, 15))],
         "Track": ["tm", "tn", *(f"tscls_{k}" for k in range(1, 15)), *(f"lums_{k}" for k in range(1, 9)),
                   *(f"gb_{k}" for k in range(1, 10))]}
# Private functions without rows of their own, and why.
NO_ROWS = {"xg": "a cell of the table", "xh": "the same", "helium_star": "star's branch for types 7 to 9"}
# Metallicities at which the two sides of a join differ in the last bit, where they agree at every one of ZS: lbagbf at M_HeF
# (about one in five), and the nuclear time when the current mass is the core's at helium ignition (one in two hundred).
Z_JOINS = [0.00015855782515907543, 0.003369123472866065]
STARS_JOIN = [(0.0003378197683712832, 1.8251987377698287), (0.002119944800729235, 1.8339780502212473)]
Z_MORE = near(2e-3)                                    # where zcnsts changes form: log10(Z / 0.02) at -1


def cells(v):
    """The values of a record, in CELLS' order."""
    if isinstance(v, giant.GbCoeffs):
        return [v.z, *v.a[1:], *v.zp[1:]]
    return [v.tm, v.tn, *v.tscls[1:], *v.lums[1:], *v.gb[1:]]


_made = {}


def coeffs(z):
    """GbCoeffs::new(z), kept for each set of primitives in use."""
    key = (num._fn["powf"], repr(z))
    if key not in _made:
        _made[key] = giant.GbCoeffs(z)
    return _made[key]


def model(name):
    """The model's function `name` on a row's arguments."""
    if name == "star":
        return lambda z, kw, mass, mt: track.star(coeffs(z), kw, mass, mt)
    if name == "GbCoeffs::new":
        return giant.GbCoeffs
    if name.startswith("GbCoeffs::"):
        return lambda z, *a: getattr(coeffs(z), name.split("::")[1])(*a)
    return lambda *a: getattr(giant, name)(*([0.0, *x] if isinstance(x, tuple) else x for x in a))


def masses(c, *more):
    return MASSES + near(0.1, 2.0, 2.5, 12.0, c.zp[2] - 0.2, c.zp[2], c.zp[3], *more)


@functools.cache
def inner(z, kw, mass, mt):
    """The locals `star` ends with: its mcbagb, mc1, mc2, mcmax and tbagb."""
    import sys
    c, out = coeffs(z), {}

    def watch(frame, event, _):
        if event == "return" and frame.f_code is track.star.__code__:
            out.update(frame.f_locals)
    sys.setprofile(watch)
    try:
        track.star(c, kw, mass, mt)
    finally:
        sys.setprofile(None)
    return out


def flips(test, grid):
    """The neighbouring doubles between which `test` changes, for each change along the sorted `grid`."""
    out = []
    for lo, hi in itertools.pairwise(sorted(grid)):
        if test(lo) == test(hi):
            continue
        was = test(lo)
        while math.nextafter(lo, INF) < hi:
            mid = lo + (hi - lo) / 2
            lo, hi = (mid, hi) if test(mid) == was else (lo, mid)
        out += [lo, hi]
    return out


@functools.cache
def turns(z):
    """The masses at which star.f takes another branch at metallicity z, beyond the round ones: the core mass at the AGB's base
    against 0.8 and 2.25, the core at the first pulse against Mx and the greatest one, and helium ignition against L(Mx)."""
    def tiny(m):
        return inner(z, 1, m, 1e-6)
    tests = [lambda m: tiny(m)["mcbagb"] < 0.8, lambda m: tiny(m)["mcbagb"] < 2.25,
             lambda m: (lambda c, t: giant.mcgbf(t.lums[8], t.gb, t.lums[6]) <= t.gb[7])(None, tiny(m)["t"]),
             lambda m: tiny(m)["ts"][14] <= tiny(m)["ts"][13], lambda m: tiny(m)["lums"][4] <= tiny(m)["lums"][6]]
    grid = [0.1 * 1.35 ** k for k in range(26)]
    return tuple(sorted({m for t in tests for m in flips(t, grid)}))


def star_rows(rng):
    out = []
    for z in ZS:
        c = coeffs(z)
        ms = masses(c, *turns(z))
        out += [(z, 1, m, m) for m in ms]
        for m in [0.05, *near(0.1)]:
            out += [(z, kw, m, m) for kw in (0, 1, 2, 4)]
        for m in [0.3, 0.9, 1.3, 1.8, 2.2, 3.5, 6.0, 9.0, 14.0, 30.0, 90.0]:
            out += [(z, kw, m, m * f) for kw in range(16) for f in (1.0, 0.6)]
            # The nuclear timescale turns at the core masses of each phase.
            for kw in (1, 4, 5, 6):
                v = inner(z, kw, m, 1e-6)
                turn = [v["mcbagb"], v["mcbagb"] + 5e-15, v["mcbagb"] + 2e-14, v["mc1"], v.get("mc2", 0.5)]
                out += [(z, kw, m, t) for t in near(*turn) + [0.5 * (v["mc1"] + v["mcbagb"]), 1.05 * v["mcbagb"], 1e-6]]
                out += [(z, kw, m, rng.uniform(0.05, 1.2) * v["mcbagb"]) for _ in range(3)]
        for m in [0.32, 0.6, 1.0, 2.0, 2.315, 5.0, 10.0, *near(10.625)]:                      # helium stars
            out += [(z, kw, m, m * f) for kw in (7, 8, 9) for f in (1.0, 0.7, 0.2)]
    out += [(0.02, kw, m, mt) for kw in (1, 7) for m in SPECIAL if m > 0 or m != m for mt in (m, 1.0)]
    # Stars on M_HeF and M_FGB that have lost most of their mass, and those of STARS_JOIN.
    for z, m in [(z, m) for z in ZS for m in near(coeffs(z).zp[2], coeffs(z).zp[3])] + STARS_JOIN:
        v = inner(z, 1, m, 1e-6)
        out += [(z, 1, m, t) for t in near(v["mc1"], v.get("mc2", 0.5)) + [0.5 * (v["mc1"] + v["mcbagb"]), 1e-6]]
    return out


def tracks():
    """Tracks of every kind whose `gb` and times the core-mass functions are given."""
    for z, m in itertools.product((1e-4, 0.004, 0.02), (0.8, 1.9, 2.3, 5.0, 20.0)):
        t = track.star(coeffs(z), 1, m, m)
        ts, gb = t.tscls, tuple(t.gb[1:])
        yield t, gb, ((gb[0], ts[4], ts[5], ts[6]), (gb[7], ts[7], ts[8], ts[9]), (gb[1], ts[10], ts[11], ts[12]))
    for m in (0.5, 2.0, 12.0):
        t = track.star(coeffs(0.02), 7, m, m)
        ts, gb = t.tscls, tuple(t.gb[1:])
        yield t, gb, ((gb[7], ts[4], ts[5], ts[6]),)


def args(name, params, rng):
    """The argument tuples of one function; `params` are its parameters' names after the coefficients."""
    if name == "GbCoeffs::new":
        return [(z,) for z in ZS + Z_EDGES + Z_MORE + [NAN, INF, 5e-4, 6e-3] + [ten(rng, -4.3, -1.3) for _ in range(40)]]
    if name == "star":
        return star_rows(rng)
    if name.startswith("GbCoeffs::"):
        out = []
        for z in ZS + [4.1e-3, 1.9e-3, ten(rng, -4.0, -1.6), *Z_JOINS]:
            c = coeffs(z)
            zp2, zp3, zp9, zp10 = c.zp[2], c.zp[3], c.zp[9], c.zp[10]
            for m in masses(c) + [ten(rng, -1.1, 2.4) for _ in range(6)]:
                lum, mc = ten(rng, -1.0, 5.5), m * rng.uniform(0.05, 0.6)
                out += {("m",): [(z, m)], ("m", "lum"): [(z, m, lum)], ("m", "mhefl"): [(z, m, zp2), (z, m, 0.0)],
                        ("m", "lum", "mhelf"): [(z, m, lum, zp2), (z, m, lum, 0.0)],
                        ("m", "mhefl", "mchefl"): [(z, m, zp2, zp9), (z, m, zp2, zp10)],
                        ("m", "mhefl", "mfgb"): [(z, m, zp2, zp3)],
                        ("m", "mc", "mhefl"): [(z, m, mc, zp2), (z, m, 1.0, zp2), (z, m, m, zp2)]}[params]
                if name.endswith("::thef"):
                    out.append((z, m, 0.0, 0.0))
        return out
    if "gb" in params:
        out = []
        for t, gb, times in tracks():
            lx, mx = t.lums[6], gb[6]
            if params == ("lum", "gb", "lx"):
                out += [(l, gb, lx) for l in near(lx) + [ten(rng, -1.0, 5.0) for _ in range(6)]]
            elif params == ("mc", "gb"):
                out += [(m, gb) for m in near(mx) + [rng.uniform(0.05, 1.5) for _ in range(6)]]
            for a, inf1, inf2, tx in times:
                if params == ("mc", "a", "gb", "tinf1", "tinf2"):
                    out += [(m, a, gb, inf1, inf2) for m in near(mx) + [rng.uniform(0.05, 1.5) for _ in range(6)]]
                elif params == ("t", "a", "gb", "tinf1", "tinf2", "tx"):
                    ts = near(tx) + [tx * rng.random() for _ in range(5)] + [tx + (inf2 - tx) * rng.random() for _ in range(5)]
                    out += [(t_, a, gb, inf1, inf2, tx) for t_ in ts + [inf1, inf2]]
        return out
    ms = MASSES + near(2.5) + [0.32, ten(rng, -1.0, 2.0)] + [m for m in SPECIAL if m > 0 or m != m]
    if params == ("m",):
        return [(m,) for m in ms + [ten(rng, -1.5, 2.4) for _ in range(120)]]
    if params == ("lum",):
        return [(l,) for l in SPECIAL + [ten(rng, -2.0, 6.0) for _ in range(120)]]
    if params == ("m", "lum", "rx", "lx"):
        return [(m, lx * ten(rng, 0.0, 1.0), ten(rng, -1.0, 0.5), lx) for m in ms for lx in (ten(rng, 1.0, 5.0), 1.0)]
    if params == ("m", "mew"):
        return [(m, w) for m in ms for w in (1.0, 0.9999, 1e-3, 2e-3, 1e-9, 0.0, rng.random())]
    if params == ("m", "mew", "r", "rc"):
        out = [(m, w, ten(rng, 0.0, 3.0), ten(rng, -2.0, 0.0)) for m in ms
               for w in (1.0, 0.9999, 1e-3, 1e-9, 5e-324, 0.0, -1.0, NAN, rng.random())]
        return out + [(m, w, rc * f, rc) for m in (0.6, 2.5, 7.0) for w in (0.9, 0.1, 1e-3) for rc in (0.013, 0.4)
                      for f in (1.0, 1.0001, 1.01, 1.1, 0.9)]
    raise ValueError(f"{name}: no grid for {params}")


def rng_of(name):
    return random.Random(f"sse::{name}")
