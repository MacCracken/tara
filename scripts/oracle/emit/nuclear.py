"""The golden module `nuclear`: the bridge to kimiya (ADR 009), which tests/nuclear.tcyr replays.

Every series over ranges that start and end on a line and a rounding to each side; every element alone, neutral and ionised, and
mixtures good and bad; the processes; and nickel from its first moment to long after, with every special value.
"""
import itertools
import math
import random

import golden as G
from emit.physics import SPECIAL
from emit.sse import INF, NAN, near, ten
from model import num, nuclear

SOLAR = [(1, 0.70), (2, 0.28), (8, 0.02)]


def refusal(mass, age):
    """The message of what nickel_decay refuses."""
    name, x = ("nickel_mass_solar", mass) if not (mass >= 0.0 and math.isfinite(mass)) else ("age_days", age)
    return f"{name} must be finite and non-negative, got {G.rust_display(x)}"


def emit():
    num.use(num.CR)
    rng = random.Random("nuclear")
    m = G.Module("nuclear")
    for k, series in enumerate(nuclear.SERIES):
        first, last = nuclear.line_nm(k + 1, k + 2), nuclear.line_nm(k + 1, k + 1 + nuclear.LINES)
        ranges = [(0.0, INF), (-INF, INF), (first, first), (last, last), (first, last), (last, first), (380.0, 750.0), (NAN, 750.0), (380.0, NAN), (INF, -INF)]
        ranges += [(a, b) for a in near(last) for b in near(first)] + [(x, x * ten(rng, 0.0, 1.0)) for x in (ten(rng, 1.9, 4.0) for _ in range(12))]
        for low, high in ranges:
            lines = nuclear.hydrogen_lines(series, low, high)
            out = [G.err("InvalidParameter")] if lines is None else [G.i(len(lines)), *map(G.f, lines)]
            m.row("nuclear::hydrogen_lines", "A" if lines is None else "B", [G.e("SpectralSeries", series), G.f(low), G.f(high)], out)
    mixtures = [[(z, 1.0)] for z in range(1, 119)] + [SOLAR, [(z, 100.0 * x) for z, x in SOLAR], [], [(0, 1.0)], [(119, 1.0)], [(-1, 1.0)]]
    mixtures += [[(1, 0.7), (2, x)] for x in SPECIAL] + [[(1, x)] for x in SPECIAL] + [[(1, 0.0), (2, 0.0)], [(1, 1e308), (2, 1e308)], [(1, 0.7), (2, -0.1)]]
    mixtures += [[(rng.randint(1, 92), rng.random()) for _ in range(rng.randint(2, 12))] for _ in range(60)]
    for mixture, ionized in itertools.product(mixtures, (0, 1)):
        m.row("nuclear::mean_molecular_weight", "B", [G.i(ionized), *(t for z, x in mixture for t in (G.i(z), G.f(x)))],
              [G.f(nuclear.mean_molecular_weight(mixture, ionized))])
    for process in ("PpChain", "CnoCycle", "TripleAlpha"):
        m.row("nuclear::process_energy_mev", "B", [G.e("FusionProcess", process)], [G.f(nuclear.process_energy_mev(process))])
    ages = [0.0, 1e-9, 1e-3, 1.0, 6.075, 8.8, 20.0, 77.236, 111.3, 365.25, 4000.0, 1e5] + [ten(rng, -3.0, 3.5) for _ in range(80)]
    inputs = [(0.07, t) for t in ages] + [(ten(rng, -4.0, 1.0), ten(rng, -1.0, 3.2)) for _ in range(80)]
    for mass, age in inputs + list(itertools.product(SPECIAL, (*SPECIAL, 10.0))) + [(0.6, x) for x in SPECIAL]:
        out = nuclear.nickel_decay(mass, age)
        m.row("nuclear::nickel_decay", "C", [G.f(mass), G.f(age)], list(map(G.f, out)) if out else [G.err("InvalidParameter"), G.s(refusal(mass, age))])
    return m
