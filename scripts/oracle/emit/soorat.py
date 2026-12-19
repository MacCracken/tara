"""The golden module `soorat`: integration/soorat.rs, what soorat draws (port plan §7, M7), and Rust's `as f32`, which narrows its
six display fields once.

A colour is across 1,000 to 40,000 K and on each edge of its fit; a B-V where the relation meets its two limits. A track or a
profile is compared whole: up to eight of its entries as they are, and all of them by a digest, where every NaN counts as one.
The functions without rows only count or append, and tests/soorat.tcyr has them.
"""
import itertools
import math
import random

import golden as G
import mpfr_ref as M
import rustsrc as R
from emit.physics import ENUMS, SPECIAL
from emit.sse import INF, NAN, ZS, near, ten
from emit.sse_evolv import digest
from model import num, soorat

FILE = "integration/soorat.rs"
ROWS = {"temperature_to_rgb", "temperature_to_bv", "HrDiagramPoint::from_star", "EvolutionTrack::from_sse_ms",
        "SpectralProfile::from_star_blackbody", "StarViz::from_star"}
TESTED = {"EvolutionTrack::new", "EvolutionTrack::push_snapshot", "EvolutionTrack::len", "EvolutionTrack::is_empty", "StarField::new",
          "StarField::push", "StarField::len", "StarField::is_empty", "StarField::default"}


def star(temperature=5772.0, luminosity=1.0, radius=1.0, lc="V"):
    return [1.0, radius, temperature, luminosity, 4.6e9, "G", 2, lc, 0.0]


def crossing(fn, want, lo, hi):
    """The neighbouring doubles between which `fn`, which falls, passes `want`."""
    while math.nextafter(lo, INF) < hi:
        mid = lo + (hi - lo) / 2
        lo, hi = (mid, hi) if fn(mid) >= want else (lo, mid)
    return [lo, hi]


def temperatures(rng):
    edges = near(1900.0, 2000.0, 6600.0, 40000.0) + crossing(soorat.temperature_to_bv, 2.0, 2000.0, 5000.0)
    edges += crossing(lambda t: -soorat.temperature_to_bv(-t), 0.4, -60000.0, -9000.0)
    return (SPECIAL + [abs(t) for t in edges] + [1000.0 + 250.0 * k for k in range(157)] + [5772.0, 1e5, 2e5]
            + [ten(rng, 2.5, 5.2) for _ in range(150)])


def entries(flat, width):
    """The tokens of `flat`, the f64s of some entries of `width`: how many entries, the first eight of them, and a digest of all."""
    one = [M.from_bits(0x7FF8000000000000) if x != x else x for x in flat]
    words = [[0x7FF8000000000000 if x != x else x] for x in one]
    return [G.i(len(flat) // width), G.i(digest(words)), *map(G.f, flat[: 8 * width])]


def calls():
    """Every row to make: (function, class, its input tokens, the model's function, its arguments, the result's tokens)."""
    rng = random.Random("soorat.rs")
    named = lambda fn: f"{FILE}::{fn}"
    # Rust's `x as f32`: ties to even either way, the ends of its range, and the values between them.
    narrow = [1.0 + 2.0 ** -24, 1.0 + 3 * 2.0 ** -24, -(1.0 + 2.0 ** -24), 16777217.0, 16777219.0, 2.0 ** -150, 3 * 2.0 ** -150, 2.0 ** -149,
              2.0 ** -126 - 2.0 ** -150, 3.4028234663852886e38, 3.4028235677973366e38, math.nextafter(3.4028235677973366e38, 0.0), 1e39, -1e39,
              0.1, 4.83, 0.65, 2.0 / 3.0, *SPECIAL]
    for x in narrow + [M.from_bits(rng.getrandbits(64)) for _ in range(60)] + [ten(rng, -44.0, 38.5) for _ in range(120)]:
        yield "f64 as f32", "B", [G.f(x)], M.f32, (x,), lambda v: [G.g(v)]
    for t in temperatures(rng):
        yield named("temperature_to_rgb"), "C", [G.f(t)], soorat.temperature_to_rgb, (t,), lambda v: map(G.g, v)
        yield named("temperature_to_bv"), "B", [G.f(t)], soorat.temperature_to_bv, (t,), lambda v: [G.f(v)]
    some = [2000.0, 3500.0, 5772.0, 6600.0, 9790.0, 30000.0, NAN, 0.0]
    for t, lc in itertools.product(some, ENUMS["LuminosityClass"]):
        lum = ten(rng, -3.0, 6.0)
        yield (named("HrDiagramPoint::from_star"), "C", [G.f(t), G.f(lum), G.e("LuminosityClass", lc)], soorat.HrDiagramPoint.from_star,
               (star(t, lum, lc=lc),), lambda v: [G.f(v[0]), G.f(v[1]), G.s(v[2]), *map(G.g, v[3])])
    place = lambda: [M.f32(rng.uniform(-1e3, 1e3)) for _ in range(3)]
    stars = [(ten(rng, 3.3, 4.7), ten(rng, -4.0, 6.0), ten(rng, -2.0, 3.2), ten(rng, -1.0, 5.0)) for _ in range(160)]
    stars += [(x, 1.0, 1.0, 10.0) for x in some + SPECIAL] + [(5772.0, x, 1.0, 10.0) for x in SPECIAL]
    stars += [(5772.0, 1.0, x, 10.0) for x in SPECIAL + narrow] + [(5772.0, 1.0, 1.0, x) for x in SPECIAL]
    for k, (t, lum, radius, distance) in enumerate(stars):
        at = [M.f32(x) for x in (NAN, INF, -0.0)] if k == 0 else place()
        yield (named("StarViz::from_star"), "C", [G.f(t), G.f(lum), G.f(radius), *map(G.g, at), G.f(distance)], soorat.StarViz.from_star,
               (star(t, lum, radius), at, distance), lambda v: map(G.g, v[0] + v[1:]))
    tracks = [(1.0, 0.02, 20), (1.0, 0.02, 0), (1.0, 0.02, 1), (1.0, 0.02, 2), (0.0, 0.02, 5), (-1.0, 0.02, 5), (NAN, 0.02, 3), (INF, 0.02, 3),
              (1.0, NAN, 3)] + [(ten(rng, -1.0, 2.0), rng.choice(ZS), rng.choice((2, 3, 8, 9, 50, 200))) for _ in range(40)]
    for mass, z, n in tracks:
        label = rng.choice(("Solar", "", "तारा ★"))
        yield (named("EvolutionTrack::from_sse_ms"), "T", [G.f(mass), G.f(z), G.s(label), G.i(n)], soorat.EvolutionTrack.from_sse_ms,
               (mass, z, label, n), lambda v: [*entries([x for p in v[0] for x in p], 3), *entries(v[1], 1), G.s(v[2])])
    profiles = [(5772.0, 300.0, 900.0, 100, [486.1, 656.3]), (5772.0, 500.0, 400.0, 100, []), (5772.0, 400.0, 500.0, 1, [1.0]), (5772.0, 400.0, 500.0, 0, []),
                (5772.0, 400.0, 400.0, 5, []), (5772.0, 400.0, 500.0, 2, []), (10.0, 0.001, 1.0, 6, [NAN]), (NAN, 400.0, 500.0, 5, []),
                (5772.0, NAN, 500.0, 4, []), (5772.0, 400.0, INF, 4, []), (5772.0, -400.0, 500.0, 10, []), (0.0, 400.0, 500.0, 3, [])]
    for _ in range(40):
        a = ten(rng, 0.0, 4.0)
        profiles.append((ten(rng, 3.0, 5.0), a, a * rng.uniform(1.001, 9.0), rng.choice((2, 7, 8, 9, 64, 257)),
                         [ten(rng, 1.0, 4.0) for _ in range(rng.choice((0, 1, 3)))]))
    for t, lo, hi, n, lines in profiles:
        yield (named("SpectralProfile::from_star_blackbody"), "C", [G.f(t), G.f(lo), G.f(hi), G.i(n), *map(G.f, lines)],
               soorat.SpectralProfile.from_star_blackbody, (star(t), lo, hi, n, lines), lambda v: [x for part in v for x in entries(part, 1)])


def emit():
    num.use(num.CR)
    named = {(f"{o}::{n}" if o else n) for o, _, n, _, _, _, _ in R.fns(FILE)}
    if named != ROWS | TESTED:
        raise ValueError(f"{FILE}: functions without rows or a reason: {named ^ (ROWS | TESTED)}")
    m = G.Module("soorat")
    for name, cls, ins, fn, args, tokens in calls():
        m.row(name, cls, ins, tokens(fn(*args)))
    return m
