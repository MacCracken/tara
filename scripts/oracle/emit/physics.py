"""The golden modules of the closed-form physics, one for each landed Rust file (port plan §4.1).

Every public function of plain values (f64s, enums, a u8) is found in the spec's record and called on a grid made from its
parameters' names: each one's special and edge values against ordinary ones, every pair of specials and of edges, and random
ordinary arguments. So a landed function cannot be left out, and one whose parameter has no range here is an error. Class A for an
enum, an integer or a text, C when the model made a transcendental call and B otherwise. A type's methods have their own rows.
"""
import importlib
import itertools
import math
import random

import golden as G
import milestones as MS
import mpfr_ref as M
import rustsrc as R
from model import num, star

FILES = ["star.rs", "classification.rs", "luminosity.rs", "atmosphere.rs", "spectral.rs", "nucleosynthesis.rs", "evolution.rs",
         "bridge.rs"]
ENUMS = {e[0]: [v[0] for v in e[4]] for f in R.FILES for e in R.enums(f) if all(v[1] == "" for v in e[4])}
CONST = {n: v for n, _, _, v, _ in R.consts("constants.rs")}
NAN, INF = math.nan, math.inf
SPECIAL = [0.0, -0.0, -1.0, NAN, INF, -INF, 5e-324, 1e-300, 1e300, 1.7976931348623157e308]


def near(*xs):
    """Each x and its two neighbours."""
    return [y for x in xs for y in (math.nextafter(x, -INF), x, math.nextafter(x, INF))]


BOUNDS = [100000.0, *(CONST[f"T_{c}_MIN"] for c in "WOBAFGKMLT"), 250.0]           # the spectral classes', hottest first
# Parameter name: (lowest, highest ordinary value, whether they spread by powers of ten, the edges).
RANGE = {
    "temperature_k": (300.0, 120000.0, True, near(*BOUNDS, 5500.0, 8000.0, M.pow(10.0, 3.7), M.pow(10.0, 3.9)) + [CONST["T_SUN"]]),
    "radius_m": (1e6, 1e12, True, [CONST["R_SUN"]]),
    "radius_solar": (0.01, 1500.0, True, [1.0]),
    "luminosity_solar": (1e-5, 1e7, True, near(1.0, *(M.pow(10.0, (CONST["M_BOL_SUN"] - m) / 2.5) for m in (10.0, 2.0, 0.0, -1.0, -4.0)))),
    "absolute_bol_mag": (-12.0, 20.0, False, [CONST["M_BOL_SUN"]]),
    "absolute_mag": (-12.0, 20.0, False, [4.83]),
    "apparent_mag": (-27.0, 30.0, False, [4.83]),
    "distance_pc": (1e-3, 1e9, True, near(10.0)),
    "modulus": (-5.0, 45.0, False, [5.0]),
    "log_g": (-1.0, 9.0, False, near(1.0, 2.0, 3.5, 4.0, 5.5, 7.0) + [4.44]),
}
# Arguments beyond the grid. The subclass turns at each tenth of its class's range.
TENTHS = [(x,) for a, b in itertools.pairwise(BOUNDS) for k in range(1, 10) for x in near(a - (a - b) * (k / 10))]
EXTRA = {"classification.rs::spectral_subclass": TENTHS}


def scalar_fns(file):
    """[(name, its parameters, its result)] of the public functions on plain values."""
    plain = {"f64", "u8", *ENUMS}
    return [(name, params, ret) for owner, trait, name, vis, params, ret, _ in R.fns(file)
            if vis == "pub" and not owner and not trait and all(t in plain for _, t in params) and
            (ret in plain | {"String"} or ret.startswith("(f64"))]


def ordinary(name, ty, rng):
    if ty in ENUMS:
        return rng.choice(ENUMS[ty])
    lo, hi, powers, _ = RANGE[name]
    return M.pow(10.0, rng.uniform(M.log10(lo), M.log10(hi))) if powers else rng.uniform(lo, hi)


def edges(name, ty):
    return ENUMS[ty] if ty in ENUMS else SPECIAL + RANGE[name][3]


def grid(params, rng, n=200):
    """The argument tuples for a function of `params`."""
    out = [tuple(ordinary(p, t, rng) for p, t in params) for _ in range(n)]
    for k, (p, t) in enumerate(params):
        for e in edges(p, t):
            for _ in range(1 if len(params) == 1 else 3):
                out.append(tuple(e if j == k else ordinary(q, u, rng) for j, (q, u) in enumerate(params)))
    if len(params) == 2:
        out += itertools.product(*((ENUMS[t] if t in ENUMS else SPECIAL) for _, t in params))
        out += itertools.product(*((ENUMS[t] if t in ENUMS else RANGE[p][3]) for p, t in params))
    return list({tuple(map(repr, a)): a for a in out}.values())                # -0.0 and 0.0 are two arguments


def token(ty, v):
    return G.f(v) if ty == "f64" else G.i(v) if ty == "u8" else G.e(ty, v) if ty in ENUMS else G.s(v)


def results(ret, v):
    return [G.f(x) for x in v] if ret.startswith("(") else [token(ret, v)]


def calls():
    """Every row to make: (file, function, parameters, result type, the model's function, its arguments)."""
    for file in FILES:
        if not MS.landed(file):
            continue
        model = importlib.import_module(f"model.{file.removesuffix('.rs')}")
        for name, params, ret in scalar_fns(file):
            rng = random.Random(f"{file}::{name}")
            yield file, name, params, ret, getattr(model, name), grid(params, rng) + EXTRA.get(f"{file}::{name}", [])


def kind(ret, fn, args):
    """The function's parity class: what the model calls over its whole grid decides between B and C."""
    if ret != "f64" and not ret.startswith("("):
        return "A"
    counts = {}
    num.count(num.CR, counts)
    for a in args:
        fn(*a)
    num.use(num.CR)
    return "C" if counts else "B"


def star_rows(m):
    """Star's constructors and the builder: what they make, or the message of what they refuse."""
    fields = ["f64"] * 5 + ["SpectralClass", "u8", "LuminosityClass", "f64"]

    def row(fn, ins, make):
        try:
            out = [token(t, v) for t, v in zip(fields, make())]
        except star.Invalid as e:
            out = [G.err("InvalidParameter"), G.s(str(e))]
        m.row(f"star.rs::{fn}", "A", ins, out)

    rng = random.Random("star.rs")
    names = ["mass", "radius_solar", "temperature_k", "luminosity_solar", "age"]
    RANGE.setdefault("mass", (0.1, 100.0, True, [1.0]))
    RANGE.setdefault("age", (1e5, 1e10, True, [4.6e9]))
    params = [(n, "f64") for n in names]
    stars = grid(params, rng, 60) + [(x, y, 5772.0, 1.0, 0.0) for x in SPECIAL for y in SPECIAL]
    row("Star::sun", [], star.Star.sun)
    for a in stars:
        c = rng.choice(ENUMS["SpectralClass"])
        row("Star::new", [*map(G.f, a), G.e("SpectralClass", c)], lambda: star.Star.new(*a, c))
    for a in stars:
        c, s = rng.choice([None, *ENUMS["SpectralClass"]]), rng.choice([None, 0, 2, 9, 10, 255])
        lc, z = rng.choice(ENUMS["LuminosityClass"]), rng.choice([0.0, -0.5, 0.3, *SPECIAL])
        b = star.Star.builder(*a).luminosity_class(lc).metallicity(z)
        b = b if c is None else b.spectral_class(c)
        b = b if s is None else b.spectral_subclass(s)
        row("StarBuilder::build", [*map(G.f, a), G.NONE if c is None else G.e("SpectralClass", c), G.NONE if s is None else G.i(s),
                                   G.e("LuminosityClass", lc), G.f(z)], b.build)


def emit():
    """{module name: Module} for the landed files."""
    out = {f.removesuffix(".rs"): G.Module(f.removesuffix(".rs")) for f in FILES if MS.landed(f)}
    if "star" in out:
        star_rows(out["star"])
    for file, name, params, ret, fn, args in calls():
        c = kind(ret, fn, args)
        for a in args:
            ins = [token(t, x) for (_, t), x in zip(params, a)]
            out[file.removesuffix(".rs")].row(f"{file}::{name}", c, ins, results(ret, fn(*a)))
    return out
