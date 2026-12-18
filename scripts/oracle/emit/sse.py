"""The argument grids of SSE's functions (port plan §7, M3: M from 0.1 to 250 at six metallicities, the clamps, the edges
of tau). The fits change formula at masses that depend on the metallicity. Those come from the model as it runs, never from
here, and each has a row on it and one ulp to either side.
"""
import functools
import itertools
import math
import random
import sys

import mpfr_ref as M
from model import sse
from model.num import max_

NAN, INF = math.nan, math.inf
SPECIAL = [0.0, -0.0, -1.0, NAN, INF, -INF, 5e-324, 1e-300, 1e300, 1.7976931348623157e308]
ZS = [1e-4, 1e-3, 0.004, 0.008, 0.02, 0.03]
MASSES = [0.1, 0.2, 0.35, 0.45, 0.6, 0.8, 1.2, 1.6, 3.0, 5.0, 8.0, 12.0, 20.0, 40.0, 60.0, 100.0, 150.0, 199.0, 220.0, 245.0, 250.0]
SOME = [0.3, 0.9, 1.05, 1.5, 6.0, 30.0, 230.0]
# The locals each fit compares the mass with.
BREAKS = {"lalpha": ("a37", "a38"), "lbeta": ("a46",), "lhook": ("a51", "mhook_"), "ralpha": ("a70", "a71", "a72"), "rbeta": ("a82",),
          "rgamma": ("a88",), "rhook": ("a94", "mhook_"), "tms_radius_sse": ("a62", "m2")}


def near(*xs):
    return [y for x in xs for y in (math.nextafter(x, -INF), x, math.nextafter(x, INF))]


# Where a fit changes with the metallicity itself, and the clamps.
Z_EDGES = near(1e-4, 8e-4, 9e-4, 1e-3, 4e-3, 1e-2, 0.03) + [1e-5, 0.05, 0.0, -1.0, 1.0]


@functools.cache
def breaks(z):
    """The masses at which a main-sequence fit changes formula at metallicity z, with their neighbours."""
    seen, found = {0.5, 0.65, 0.7, 1.0, 1.1, 2.0, 16.0, 200.0}, set()

    def watch(frame, event, _):
        name = frame.f_code.co_name
        if event == "return" and name in BREAKS and frame.f_globals is vars(sse):
            found.add(name)
            seen.update(frame.f_locals[v] for v in BREAKS[name])
    sys.setprofile(watch)
    try:
        sse.ms_luminosity(1.05, z, 0.5)
        sse.ms_radius(1.05, z, 0.5)
    finally:
        sys.setprofile(None)
    if found != set(BREAKS):
        raise ValueError(f"fits that did not run: {set(BREAKS) - found}")
    z = sse.clamp(z, 1e-4, 0.03)
    seen |= {sse.mhook(sse.zeta(z)) - 0.3, *(m + 0.1 for m in list(seen) if 0.9 < m < 1.4)}
    return near(*sorted(seen))


def ten(rng, lo, hi):
    return M.pow(10.0, rng.uniform(lo, hi))


def stars(rng):
    """(mass, z): every break and mass at every metallicity, some masses at every metallicity edge, random and special ones."""
    out = [(m, z) for z in ZS for m in MASSES + breaks(z)]
    out += [(m, z) for z in Z_EDGES for m in SOME]
    out += [(ten(rng, -1.1, 2.4), ten(rng, -4.3, -1.3)) for _ in range(150)]
    return out + list(itertools.product(SPECIAL, SPECIAL)) + [(m, 0.02) for m in SPECIAL] + [(1.05, z) for z in SPECIAL]


def hook(mass, z):
    """The fractional ages at which the hook starts and ends."""
    z = sse.clamp(z, 1e-4, 0.03)
    mu = sse.thook_fraction(mass, sse.zeta(z))
    f = max_(mu, sse.tms_floor_fraction(z))
    return 0.99 * mu / f, mu / f


def ages(rng):
    """(mass, z, tau) for the functions of the fractional age."""
    out = [(m, z, rng.random()) for m, z in stars(rng)]
    for z, m in itertools.product(ZS, SOME):
        edges = near(5e-8, 1.0, *hook(m, z)) + [0.0, -0.0, 0.3, 0.9, 0.98, -0.1, 1.5, NAN, INF, -INF]
        out += [(m, z, t) for t in edges]
    return out


def args(name, params):
    """The argument tuples of the function `name`. The private ones take a Z inside the fits' range, and its zeta."""
    rng = random.Random(f"sse.rs::{name}")
    if params == ["mass", "z"]:
        out = stars(rng)
    elif params == ["mass", "z", "tau"]:
        out = ages(rng)
    elif params == ["mass", "z", "age_years"]:
        out = [(m, z, t * max_(sse.ms_lifetime(m, z), 0.0)) for m, z, t in ages(rng)]
        out += [(m, 0.02, t) for m in (0.3, 1.0, 30.0) for t in SPECIAL + [4.6e9]]
    elif params == ["mass", "luminosity_solar", "z"]:
        out = [(m, ten(rng, -1.0, 5.5), z) for m, z in stars(rng)] + [(m, l, 0.02) for m in (1.0, 5.0) for l in SPECIAL]
    elif params in (["mass", "z", "tau_hg"], ["mass", "z", "tau_rgb"]):
        from emit import sse_giant as late
        out = [(m, z, rng.random()) for z in ZS for m in late.masses(late.coeffs(z), *late.turns(z))]
        out += [(m, z, t) for z in ZS for m in SOME for t in (0.0, 1.0, *near(1.0), -0.1, 1.5, NAN, INF, -INF)]
        out += [(m, z, rng.random()) for z in Z_EDGES + late.Z_MORE for m in SOME]
        out += [(m, z, 0.5) for m, z in itertools.product(SPECIAL, (0.02, NAN))] + [(1.05, z, 0.5) for z in SPECIAL]
    elif params == ["mass"]:
        out = [(m,) for m in SPECIAL + MASSES + [ten(rng, -1.5, 2.4) for _ in range(150)]]
    elif params in (["mass", "ze"], ["mass", "ze", "z"]):
        held = ((m, sse.clamp(z, 1e-4, 0.03)) for m, z in stars(rng))
        out = [(m, sse.zeta(z), z)[:len(params)] for m, z in held if m > 0 or m != m]
    elif params in (["z"], ["ze"]):
        zs = ZS + Z_EDGES + [ten(rng, -4.3, -1.3) for _ in range(150)] + [NAN]
        zs = [sse.clamp(z, 1e-4, 0.03) for z in zs]
        out = [(sse.zeta(z) if params == ["ze"] else z,) for z in zs]
    elif params == ["tau", "mu", "f_ms"]:
        out = [(t, mu, max_(mu, f)) for mu in (0.5, 0.9, 0.95, 0.99, 1.0) for f in (0.95, 0.98, 0.99)
               for t in near(0.99 * mu / max_(mu, f), mu / max_(mu, f)) + [0.0, 0.5, 1.0, NAN, rng.random()]]
    else:
        raise ValueError(f"sse.rs::{name}: no grid for {params}")
    return list({tuple(map(repr, a)): a for a in out}.values())
