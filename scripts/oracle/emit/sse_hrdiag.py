"""The argument grids of sse/hrdiag.rs and of the public functions on it (port plan §7, M5), and how their rows spell what they
pass around: a track goes in as the type and the two masses `star` makes it from, options as their six fields, and an evaluator's
state comes out as its type and four numbers.

The ages are the star's own: each phase's edges, from the model, with a neighbour to either side. The rows of `evolve_with` hold
the constant-mass grid of sse_ref.py, which meets every phase of 92 stars, and 1.1.0's sixteen pinned rows.
"""
import itertools
import math
import random

import golden as G
import rustsrc as R
import sse_ref
from emit.sse import INF, NAN, ZS, near, ten
from emit.sse_giant import coeffs, masses
from model import giant, hrdiag, sse, track

# Private functions without rows of their own, and why.
NO_ROWS = {"evolve_helium_star": "helium_star under another name",
           "massless_remnant": "a constant, which remnant and helium_remnant give"}
KINDS = ["ZeroAgeHeliumStar", "HeliumWhiteDwarf", "EvolvedHeliumStar"]
PUBLIC = ("timescales", "evolve", "evolve_with", "evolve_helium_star", "evolve_helium_star_with")
ODD = [NAN, INF, -INF, -1.0, -0.0, 1e300, 0.5, 0.5]
WINDY = (0.5, 0.5, "ModifiedMestel", "Belczynski2002", "CoreMass", 3.0)            # SseOptions::default()
COOLING, NSBH, WDMASS = ("Mestel", "ModifiedMestel"), ("Hurley2000", "Belczynski2002"), ("CoreMass", "Hpe1995")
CALM = (0.0, 0.5, "ModifiedMestel", "Belczynski2002", "CoreMass", 3.0)              # SseOptions::without_winds()
OTHERS = [(0.0, 0.5, w, n, m, x) for w, n, m, x in itertools.product(COOLING, NSBH, WDMASS, (3.0, 1.3))]
STARS = [0.05, 0.1, 0.12, 0.3, 0.5, 0.56, 0.8, 1.0, 1.6, 1.9, 2.3, 3.0, 5.0, 8.0, 10.0, 12.0, 16.0, 20.0, 30.0, 60.0, 100.0, 180.0]


class Z(float):
    """A metallicity that stands for its coefficients."""


def model(name, public=False):
    """The model's function `name`, hrdiag.rs's or sse.rs's `public` one, on a row's arguments: a Z is its coefficients, (kw, initial mass, current mass) its track, and
    six values are options. An Event is the list it is in the model."""
    fn = public_model(name) if public else getattr(hrdiag, name)

    def call(*a):
        out, c = [], None
        for x in a:
            if isinstance(x, Z):
                c = coeffs(x + 0.0)
                out.append(c)
            elif isinstance(x, list):
                out.append(x)
            elif isinstance(x, tuple):
                out.append(track.star(c, *x) if len(x) == 3 else sse.SseOptions(*x))
            else:
                out.append(x)
        return fn(*out)
    return call


def public_model(name):
    """A public function as a wrapper of SseModel, whose metallicity alone it checks itself; the two without options take the
    default ones."""
    if name in ("evolve", "evolve_helium_star"):
        full = public_model(f"{name}_with")
        return lambda mass, z, age: full(mass, z, age, sse.SseOptions())

    def call(mass, z, *rest):
        if z != z:
            return None if name == "timescales" else sse.INVALID_STATE
        m = object.__new__(sse.SseModel)
        m.coeffs = coeffs(z)
        return getattr(m, name)(mass, *rest)
    return call


def inputs(ty, x):
    """The tokens of a track's, an event's or options' argument."""
    if ty == "&Event":
        return [G.f(x[0]), G.e("CoreEvent", x[1]), G.f(x[2])]
    if ty == "&Track":
        return [G.i(x[0]), G.f(x[1]), G.f(x[2])]
    eta, wind, cooling, nsbh, wd, most = x
    return [G.f(eta), G.f(wind), G.e("WhiteDwarfCooling", cooling), G.e("NsBhMass", nsbh), G.e("WhiteDwarfMass", wd), G.f(most)]


def results(ret, v):
    """The tokens of a result of one of RESULTS' types."""
    if ret == "HrState":
        return [G.i(v.kw), *map(G.f, (v.mt, v.mc, v.lum, v.r))]
    if ret == "StellarState":
        kw, lum, r, temperature, fraction, mt, mc = v
        return [G.e("SsePhase", sse.StellarType.phase(kw)), *map(G.f, (lum, r, temperature, fraction)),
                G.e("StellarType", sse.StellarType.NAMES[kw]), G.f(mt), G.f(mc)]
    if v is None:
        return [G.NONE]
    if ret == "Option<Event>":
        return [G.f(v[0]), G.e("CoreEvent", v[1]), *([G.f(v[2])] if v[1] == "EvolvedHeliumStar" else [])]
    return list(map(G.f, v))


RESULTS = ("HrState", "AgbEnd", "Option<Event>", "StellarState", "Option<SseTimescales>")


def edges(c, m):
    """The ages (Myr) at which a star of mass m changes phase at constant mass."""
    t = track.star(c, 1, m, m)
    ts = t.tscls
    ev = hrdiag.core_reaches_total_mass(c, t, m, m)
    end = hrdiag.agb_end(c, t, m, m)[0]
    return [t.tm, ts[1], ts[2], ts[2] + ts[3], ts[13], end, *([ev[0]] if ev else [])]


def phases(c, m, rng):
    """Ages across a star's life: its phases' edges, two ages inside each, and after the end."""
    marks = sorted({0.0, *(t for t in edges(c, m) if math.isfinite(t) and t >= 0)})
    out = [0.0, *near(*marks[1:])]
    for a, b in itertools.pairwise(marks):
        out += [a + (b - a) * rng.random() for _ in range(3)]
    return out + [marks[-1] * 1.0005, marks[-1] + 0.05, marks[-1] + 50.0, marks[-1] + 9000.0, *near(marks[-1] + 9000.0), 20000.0]


def helium_ages(c, m, rng):
    t = track.star(c, 7, m, m)
    tm, end = t.tm, t.tscls[14]
    return ([0.0, *near(tm, end), tm * rng.random(), tm * rng.random(), end * 1.01, end + 1000.0, end + 20000.0]
            + [tm + (end - tm) * f for f in (0.02, 0.2, 0.5, 0.8, 0.97, 0.999, rng.random())])


def helium_masses(c):
    return [0.2, 0.28, 0.35, 0.5, 0.8, 1.0, *near(1.6, c.zp[10]), 1.5, 2.0, 2.3, 3.5, 6.0, 10.0, 10.625, 14.0, 25.0, 60.0, 70.0, 100.0]


def options(rng):
    return CALM if rng.random() < 0.5 else rng.choice(OTHERS)


def tracks(rng):
    """(z, type, initial mass, current mass, its track) for the pieces the wind integrator shares."""
    for z in ZS:
        c = coeffs(z)
        for m in masses(c):
            if m < 0.1:
                continue
            for mt in (m, m * rng.uniform(0.4, 0.99)):
                kw = rng.choice((1, 4, 5, 6))
                yield z, kw, m, mt, track.star(c, kw, m, mt)


def args(name, params, rng):
    """The argument tuples of one function of hrdiag.rs; `params` are its parameters' names."""
    mass = [0.1, 0.3, 0.46, 0.6, 0.9, 1.2, *near(1.44), 1e-6, 4e-6, *near(5e-6, 5e-4), 2.0, 5.0, 1e-300, *(ten(rng, -2.0, 0.2) for _ in range(40))]
    if name == "evolve":
        out = []
        for z in ZS:
            c = coeffs(z)
            ms = STARS + near(c.zp[1] - 0.3, c.zp[2], c.zp[3]) + [ten(rng, -1.0, 2.2) for _ in range(6)]
            out += [(Z(z), m, t, options(rng)) for m in ms for t in phases(c, m, rng)]
        return out
    if name == "helium_star":
        return [(Z(z), m, t, options(rng)) for z in ZS for m in helium_masses(coeffs(z)) for t in helium_ages(coeffs(z), m, rng)]
    if name == "main_sequence":
        return [(Z(z), m, t) for z in ZS for m in near(coeffs(z).zp[1] - 0.3) + [0.2, 1.0, 9.0] for t in (0.0, rng.random(), 1.0)]
    if name in ("remnant_formation_time", "hg_end_core_mass", "hg_end_radius", "core_reaches_total_mass", "agb_end"):
        out = []
        for z, kw, m, mt, _ in tracks(rng):
            row = {"m": (Z(z), (kw, m, mt), m), "mt": (Z(z), (kw, m, mt), m, mt)}["mt" if "mt" in params else "m"]
            out.append(row)
        if name == "core_reaches_total_mass":                          # light envelopes meet it in the gap, on the branch, and in between
            for z in ZS:
                for m in (0.5, 0.9, 1.5, 1.9, 2.2, 3.0, 6.0, 11.0, 25.0, 70.0):
                    c = coeffs(z)
                    t = track.star(c, 1, m, m)
                    top = c.mcagbf(m)
                    out += [(Z(z), (1, m, x), m, x) for x in near(top, giant.mcgbf(t.lums[4], t.gb, t.lums[6]),
                                                                  c.mcheif(m, c.zp[2], c.zp[9]), c.mcheif(m, c.zp[2], c.zp[10]))]
                    out += [(Z(z), (1, m, f * top), m, f * top) for f in (0.02, 0.1, 0.3, 0.5, 0.6, 0.75, 0.9, 0.99, 1.0, 1.001)]
                    out += [(Z(z), (1, m, x), m, x) for x in near(hrdiag.hg_end_core_mass(coeffs(z), t, m))]
            # Light envelopes on M_HeF and M_FGB, where the event's kind and the branch's rule change; and two cores of the mass
            # the giant branch starts with, whose time on it rounds to just before that.
            for z in ZS:
                c = coeffs(z)
                for m in near(c.zp[2], c.zp[3]):
                    ends = (hrdiag.hg_end_core_mass(c, track.star(c, 1, m, m), m), c.mcheif(m, c.zp[2], c.zp[10]), c.mcagbf(m))
                    out += [(Z(z), (1, m, x), m, x) for e in ends for x in (0.6 * e, 0.99 * e, 0.9999 * e)]
            for z, m, x in ((0.00010833854381924016, 1.1222206710793914, 0.23128994209709114),
                            (0.01377811350124851, 0.7486480007777879, 0.13839826000997132)):
                out.append((Z(z), (1, m, x), m, x))
        return out
    if name == "after_core_event":
        return [(Z(z), m, t + dt, [t, kind, 0.4 if kind == "EvolvedHeliumStar" else 0.0], o) for z in (1e-3, 0.02) for m in (0.25, 0.5, 3.0)
                for t in (0.0, 900.0) for dt in (0.0, 2.0, 5000.0) for kind in KINDS for o in (CALM, OTHERS[0])]
    if name == "giant":
        out = []
        for z, m in itertools.product(ZS, STARS[3:]):
            c = coeffs(z)
            t = track.star(c, 1, m, m)
            ts = t.tscls
            marks = [t.tm, ts[1], ts[2], ts[2] + ts[3], ts[13], hrdiag.agb_end(c, t, m, m)[0]]
            for kw, (a, b) in zip((2, 3, 4, 5, 6), itertools.pairwise(marks)):
                if b > a:
                    out += [(Z(z), (kw, m, m), kw, m, m, a + (b - a) * rng.random(), options(rng)) for _ in range(2)]
        return out
    if name == "core_helium_burning":
        out = []
        for z, kw, m, mt, t in tracks(rng):
            c, ts = coeffs(z), t.tscls
            tbl = c.tblf(m, c.zp[2], c.zp[3])
            loop = ts[2] + (tbl if m > c.zp[3] else 1.0 - tbl) * ts[3]            # where the giant and the blue parts meet
            ages = [ts[2], ts[2] + ts[3], *near(loop), *(ts[2] + ts[3] * rng.random() for _ in range(3))]
            out += [(Z(z), (kw, m, mt), m, mt, a) for a in ages if ts[2] <= a <= ts[2] + ts[3]]
        return out
    if name == "core_luminosity_radius":
        out = []
        for z, _, m, mt, t in tracks(rng):
            c, ts = coeffs(z), t.tscls
            mc = rng.uniform(0.3, 0.95) * c.mcagbf(m)
            for kw in range(2, 10):
                age = ts[2] + ts[3] * rng.random() + (ts[3] * 1.2 if kw == 5 else 0.0)
                out.append((Z(z), (min(kw, 6), m, mt), kw, m, mc, mc * rng.random(), age, options(rng)))
        return out
    if name == "white_dwarf":
        return [(Z(z), kw, m, t, o) for z in (1e-4, 0.02) for kw in (10, 11, 12) for m in mass[:17] + [rng.uniform(0.2, 1.4)]
                for t in (0.0, *near(9000.0), 100.0, 15000.0) for o in (CALM, OTHERS[0])]
    if name == "wd_luminosity_at_birth":
        return [(Z(z), m, x, o) for z in ZS for m in mass[:8] for x in (4.0, 16.0) for o in (CALM, OTHERS[0])]
    if name == "helium_remnant":
        return [(Z(0.02), m, mc, t, o) for m in (*near(1.6), 1.0, 2.5, 8.0) for mc in (0.5, *near(1.44), 1.2, 2.0, 6.0) for t in (0.0, 5.0)
                for o in (CALM, OTHERS[2], OTHERS[5])]
    if name == "remnant":
        return [(Z(0.02), m, mc, b, t, o) for m in (0.8, 3.0, 9.0, 25.0) for mc in (0.6, *near(1.44), 3.0, 7.0)
                for b in (1.0, *near(1.6), 5.0) for t in (0.0, 80.0) for o in (CALM, OTHERS[2], OTHERS[5])]
    if name in ("compact_object", "compact_remnant_mass"):
        cores = [1.44, 2.0, *near(2.5, 5.0, 7.6), 6.0, 7.0, 9.0, 20.0, *(rng.uniform(1.4, 12.0) for _ in range(20))]
        middle = (rng.choice((0.0, 0.05, *near(0.1), 30.0)) for _ in itertools.count())
        rows = [(mc, mc * f, next(middle), o) for mc in cores for f in (1.1, 2.5) for o in (CALM, OTHERS[1], OTHERS[4], OTHERS[7])]
        rows += [(7.6, mt, 1.0, CALM) for mt in (9.0, 12.0, 30.0, 49.2980849366499)]                    # where all of the star falls back
        for mc, mt in ((2.0, 9.0), (6.0, 20.0)):                                              # a remnant of just the greatest mass
            rows.append((mc, mt, 1.0, (*CALM[:5], hrdiag.compact_remnant_mass(mc, mt, sse.SseOptions()))))
        return rows if name == "compact_object" else [(a, b, o) for a, b, _, o in rows]
    if name == "hpe1995_white_dwarf_mass":
        return [(Z(z), m) for z in ZS for m in (0.5, *near(1.0), 3.0, 8.0, 30.0)]
    if name == "neutron_star_luminosity":
        return [(m, t) for m in (1.2, 1.44, 2.9, rng.uniform(1.0, 3.0)) for t in (0.0, *near(0.1), 1.0, 1e4, ten(rng, -1.0, 4.0))]
    if name in ("helium_mtc", "wd_radius"):
        return [(m,) for m in mass + [0.2, 0.214, *near(0.31 / 0.45)]]
    if name == "perturb":
        out = [(ten(rng, -0.5, 1.5), w, ten(rng, 0.0, 5.0), ten(rng, 0.0, 3.0), ten(rng, -1.0, 2.0), ten(rng, -2.0, 0.0))
               for w in (*near(1.0), 0.999, 0.5, 0.05, 1e-3, 1e-6, 0.0, -0.1, 3.0) for _ in range(12)]
        return out + [(1.0, 0.3, 100.0, r, 10.0, 0.5) for r in (*near(0.5), 0.4, 0.51)]
    raise ValueError(f"{name}: no grid for {params}")


def public(name, rng):
    """The argument tuples of a public function of sse.rs that stands on hrdiag.rs."""
    bad = [(m, 0.02, 1e9) for m in (0.0, -0.0, -1.0, NAN, INF, -INF)] + [(1.0, z, 1e9) for z in (NAN, INF, -INF, -1.0, 0.0, 1.0)]
    bad += [(1.0, 0.02, t) for t in (NAN, INF, -INF, -1.0, -0.0, 0.0)] + [(5e-324, 0.02, 1.0), (1e300, 0.02, 1.0), (1e-300, 0.02, 1e9),
                                                                    (5e-324, 0.02, 0.0)]
    if name == "timescales":
        out = [(m, z) for z in ZS for m in masses(coeffs(z)) + STARS]
        return out + [(m, z) for m, z, _ in bad] + [(ten(rng, -1.2, 2.4), ten(rng, -4.3, -1.3)) for _ in range(80)]
    if not name.endswith("_with"):                                      # the default options, and so winds
        age = lambda: ten(rng, 5.0, 10.3)
        if name == "evolve":
            out = [(m, z, t * 1e6) for z, m, t, *_ in R.pinned_sse_rows()["evolve_with_winds_matches_sse_reference"]]
            return out + [(ten(rng, -1.3, 2.2), rng.choice(ZS), age()) for _ in range(30)] + bad
        return [(ten(rng, -1.0, 1.9), rng.choice(ZS), age()) for _ in range(30)] + [b for b in bad if b[2] != INF]
    out = []
    for _ in range(30):                                                 # winds, whose own rows are sse_evolv.py's
        o = (rng.choice((0.5, 0.2, 2.0)), rng.choice((0.5, 0.0, 2.0)), *options(rng)[2:])
        out.append((ten(rng, -0.7, 2.0), rng.choice(ZS), ten(rng, 6.0, 10.3), o))
    if name == "evolve_with":                                           # the least mass that has winds, as the first and as a giant
        out += [(m, z, t, WINDY) for m in near(0.1) for z, t in ((1e-4, 2.19e12), (0.02, 3.8e12), (0.02, 4.5e12))]
    for z in ZS:
        c = coeffs(z)
        if name == "evolve_with":
            out += [(m, z, t * 1e6, options(rng)) for m in STARS for t in phases(c, m, rng)[::3]]
            out += [(m, z, t, (0.5, *options(rng)[1:])) for m in (0.02, 0.05, 0.0999) for t in (0.0, 1e9, 1e12)]         # too light for winds
        else:
            out += [(m, z, t * 1e6, options(rng)) for m in helium_masses(c) for t in helium_ages(c, m, rng)[::2]]
    if name == "evolve_with":
        pinned = [row[:3] for row in R.pinned_sse_rows()["evolve_matches_sse_reference"]]
        out += [(m, z, t * 1e6, CALM) for z, m, t in pinned + sse_ref.grid(sse_ref.CONST_M)]
    for _ in range(120):                                                # numbers no option should be, which an f64 can hold
        o = (rng.choice(ODD + [1e-14, math.nextafter(1e-14, 0), 1e3]), rng.choice(ODD + [10.0]), *options(rng)[2:5], rng.choice(ODD + [0.0, 1e-3, 100.0]))
        out.append((ten(rng, -1.0, 1.9 if "helium" in name else 2.4), rng.choice(ZS), ten(rng, 5.0, 11.0), o))
    return out + [(m, z, t, CALM) for m, z, t in bad] + [(1.0, 0.02, 4.6e9, (1e-14, *CALM[1:]))]


def rng_of(name):
    return random.Random(f"hrdiag::{name}")
