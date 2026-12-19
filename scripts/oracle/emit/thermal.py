"""The golden module `thermal`: the bridge to ushma (ADR 008), which tests/thermal.tcyr replays.

Every special value in every argument, the temperatures and pressures of stars' atmospheres and far past them, and the edges at which
a ratio leaves the f64s: where the first ion is, and where there is no atom left.
"""
import itertools
import math
import random

import golden as G
from emit.optics import edge
from emit.physics import SPECIAL
from emit.sse import near, ten
from model import num, thermal

# (ionisation energy in eV, the partition functions of the atom and the ion): H, Ca, Na, Fe, He and He+.
ELEMENTS = [(13.598434599702, 2.0, 1.0), (6.11315520, 1.32, 2.30), (5.13907696, 2.0, 1.0), (7.9024681, 25.0, 30.0), (24.587389011, 1.0, 2.0), (54.4177655282, 2.0, 1.0)]


def emit():
    num.use(num.CR)
    rng = random.Random("thermal")
    m = G.Module("thermal")

    def row(name, *a):
        m.row(f"thermal::{name}", "C", map(G.f, a), [G.f(getattr(thermal, name)(*a))])
    first = edge(lambda t: thermal.hydrogen_ionization(t, 20.0) > 0.0, 10.0, 5000.0)            # the first ion
    first += edge(lambda t: thermal.hydrogen_excitation(t) > 0.0, 10.0, 5000.0)                 # the first atom in the second level
    last = edge(lambda t: thermal.saha_ratio(t, 20.0, 13.598434599702, 2.0, 1.0) == math.inf, 1e6, 1e300)
    temperatures = (SPECIAL + first + last + [5777.0, 9520.0, 9600.0, 9870.0, 85400.0, 1e12, 1e150] + [1000.0 + 500.0 * k for k in range(60)]
                    + [ten(rng, 2.0, 8.0) for _ in range(120)])
    for t in temperatures:
        row("hydrogen_excitation", t)
        for p in (20.0, ten(rng, -3.0, 6.0)):
            row("hydrogen_ionization", t, p)
            row("balmer_strength", t, p)
    for t, p in itertools.product([5777.0, 9600.0, *SPECIAL], SPECIAL + near(1.0)):
        row("hydrogen_ionization", t, p)
        row("balmer_strength", t, p)
    good = [5777.0, 1.5, 6.1131552, 1.32, 2.30]
    for k in range(5):
        for x in SPECIAL:
            row("saha_ratio", *good[:k], x, *good[k + 1:])
    for energy, lower, upper in ELEMENTS:
        for _ in range(40):
            row("saha_ratio", ten(rng, 3.0, 5.5), ten(rng, -2.0, 5.0), energy, lower, upper)
    return m
