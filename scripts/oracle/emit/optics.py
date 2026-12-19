"""The golden module `optics`: the bridge to prakash (ADR 007), which tests/optics.tcyr replays.

Temperatures are the special values, those a star can have, and the edges of the bridge's own rules, each found in the running model:
where the Planck function's guard leaves no visible light, where a colour's blue or red part is cut off at 0, and where sRGB's curve
changes form.
"""
import math
import random

import golden as G
from emit.physics import SPECIAL
from emit.sse import INF, near, ten
from model import num, optics

NAMES = ("blackbody_xyz", "blackbody_chromaticity", "blackbody_srgb", "luminous_efficacy", "illuminance")


def edge(test, lo, hi):
    """The neighbouring doubles between which `test` turns from false to true."""
    if test(lo) or not test(hi):
        raise ValueError("no such edge there")
    while math.nextafter(lo, INF) < hi:
        mid = lo + (hi - lo) / 2
        lo, hi = (lo, mid) if test(mid) else (mid, hi)
    return [lo, hi]


def temperatures(rng):
    srgb = optics.blackbody_srgb
    curve = float.fromhex("0x1.4b6c2cp-5")                      # sRGB's value at the join, 12.92 * 0.0031308, as an f32
    edges = edge(lambda t: optics.sums(t) is not None, 1.0, 100.0)          # the first light
    edges += edge(lambda t: srgb(t)[2] > 0.0, 1000.0, 3000.0)               # the first blue
    edges += edge(lambda t: srgb(t)[2] > curve, 1000.0, 3000.0)             # past the curve's join
    edges += edge(lambda t: srgb(t)[1] > 0.0, 100.0, 1500.0)                # the first green
    edges += edge(lambda t: srgb(t)[2] == 1.0, 5000.0, 8000.0)              # blue the brightest
    return (SPECIAL + edges + [10.0, 2855.54, 5772.0, 6504.0, 1e10, 1e76, 1e78, 1e200, 1e290, 1e306]
            + [500.0 + 250.0 * k for k in range(160)] + [ten(rng, 1.3, 6.0) for _ in range(200)])


def emit():
    num.use(num.CR)
    rng = random.Random("optics")
    m = G.Module("optics")
    for t in dict.fromkeys(map(repr, temperatures(rng))):
        t = float(t)
        for name in NAMES[:4]:
            out = getattr(optics, name)(t)
            out = out if isinstance(out, tuple) else (out,)
            m.row(f"optics::{name}", "C", [G.f(t)], map(G.g if name == "blackbody_srgb" else G.f, out))
    stars = [(1.0, 5772.0, 1.0 / 206264.80624709636), (25.4, 9940.0, 2.637), (0.00155, 2992.0, 1.302)]
    stars += [(ten(rng, -5.0, 6.5), ten(rng, 3.2, 5.0), ten(rng, -5.0, 5.0)) for _ in range(120)]
    stars += [(1.0, 5772.0, d) for d in SPECIAL + near(1.0)] + [(x, 5772.0, 10.0) for x in SPECIAL] + [(1.0, t, 10.0) for t in SPECIAL]
    for a in stars:
        m.row("optics::illuminance", "C", map(G.f, a), [G.f(optics.illuminance(*a))])
    return m
