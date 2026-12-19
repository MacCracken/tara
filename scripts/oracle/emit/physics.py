"""The golden modules of the physics, one for each landed Rust file (port plan §4.1); SSE's argument grids are sse.py's,
sse_giant.py's, sse_hrdiag.py's and sse_evolv.py's.

Every public function of plain values (f64s, enums, a u8) is found in the spec's record and called on a grid made from its
parameters' names: each one's special and edge values against ordinary ones, for two parameters every pair of those, and
random ordinary arguments. So a landed function cannot be left out, and one whose parameter has no range here is an error. Class A for an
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
from emit import sse, sse_evolv, sse_giant, sse_hrdiag
from model import evolution, num, star

FILES = ["star.rs", "classification.rs", "luminosity.rs", "atmosphere.rs", "spectral.rs", "nucleosynthesis.rs", "evolution.rs",
         "bridge.rs", "sse.rs", "sse/giant.rs", "sse/track.rs", "sse/hrdiag.rs", "sse/evolv.rs"]
ENUMS = {e[0]: [v[0] for v in e[4]] for f in R.FILES for e in R.enums(f) if all(v[1] == "" for v in e[4])}
# The public structs of plain fields, which a function can give: their fields' types, in order.
RECORDS = {s[0]: [f[2] for f in s[4]] for f in R.FILES for s in R.structs(f)
           if s[1] == "pub" and all(f[2] in {"f64", "u8", *ENUMS} for f in s[4])}
CONST = {n: v for n, _, _, v, _ in R.consts("constants.rs")}
NAN, INF = math.nan, math.inf
CONST_WD = next(v for n, _, _, v, _ in R.consts("evolution.rs") if n == "CHANDRASEKHAR_LIMIT")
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
    "luminosity_w": (1e21, 1e33, True, [CONST["L_SUN"]]),
    "mass_solar": (0.08, 150.0, True, near(0.43, 2.0, 8.0, 25.0, 55.0) + [1.0]),
    "initial_mass_solar": (0.08, 150.0, True, near(8.0, 25.0, (CONST_WD - 0.394) / 0.109) + [1.0, 100.0]),
    "age_years": (1e4, 2e10, True, near(1e6) + [4.6e9]),
    "t_eff": (2000.0, 60000.0, True, [CONST["T_SUN"]]),
    "optical_depth": (0.0, 100.0, False, [2.0 / 3.0, -2.0 / 3.0]),
    "density_gcc": (1e-9, 1e6, True, [150.0]),
    "x": (0.0, 1.0, False, [0.74, 1.0]),
    "z": (1e-4, 0.04, True, [0.02]),
    "hydrogen_fraction": (0.0, 1.0, False, near(0.74, 1.48)),
    "helium_fraction": (0.0, 1.0, False, [0.98]),
    "cno_fraction": (1e-5, 0.03, True, [0.01]),
    "mean_molecular_weight": (0.5, 2.0, False, [1.3]),
    "gravity_ms2": (0.1, 1e6, True, [274.0]),
    "mu": (0.0, 1.0, False, [1.0, 0.5]),
    "u": (-0.5, 1.5, False, [0.6, 1.0]),
    "a": (-0.5, 1.5, False, [0.4]),
    "b": (-0.5, 1.5, False, [0.2]),
    "wavelength_m": (1e-9, 1e2, True, [500e-9]),
    "wavelength_nm": (10.0, 1e5, True, [500.0]),
    "rest_wavelength": (10.0, 1e5, True, [500.0]),
    "radial_velocity_ms": (-3.1e8, 3.1e8, False, near(CONST["C"], -CONST["C"]) + [1000.0, 1e6, -1e6]),
    "rest_wavelength_m": (1e-9, 1e-4, True, [656.3e-9]),
    "atom_mass_kg": (1e-27, 5e-25, True, [CONST["AMU"]]),
    "wavelength": (499.0, 501.0, False, [500.0]),
    "center": (499.0, 501.0, False, [500.0]),
    "sigma": (0.01, 10.0, True, [0.1]),
    "gamma": (0.01, 10.0, True, [0.1]),
    "sigma_g": (0.01, 10.0, True, near(1e-30) + [0.1]),
    "gamma_l": (0.01, 10.0, True, near(1e-30) + [0.05]),
    "core_temperature_k": (1e6, 5e8, True, near(*(1e6 * t for t in (10, 14, 17, 23, 100))) + [15.7e6]),
}
# A file whose parameter means something else than its name's range: the rates are for stellar cores.
MEANS = {"nucleosynthesis.rs": {"temperature_k": "core_temperature_k"}}
# Arguments beyond the grid. The subclass turns at each tenth of its class's range; the Planck function at exponents 1 and 700;
# opacity is for a star's interior; a Voigt profile has its own answer where neither width is above 0; and a star's phase
# changes at fractions of its own lifetime.
HC_K = CONST["H"] * CONST["C"] / CONST["K_B"]
EXTRA = {
    "classification.rs::spectral_subclass": [
        (x,) for a, b in itertools.pairwise(BOUNDS) for k in range(1, 10) for x in near(a - (a - b) * (k / 10))],
    "spectral.rs::planck_radiance": [(x, t) for t in (400.0, 5772.0, 41234.5) for e in (1.0, 700.0) for x in near(*near(HC_K / (t * e)))],
    "atmosphere.rs::kramers_opacity": [(d, t, 0.7, 0.02) for d in (1.0, 150.0) for t in (1e5, 1e6, 1.57e7, 3.3e8)],
    "evolution.rs::evolutionary_phase": [
        (m, t) for m in (0.1, 0.43, 1.0, 1.9, 3.0, *near(8.0), 24.0, *near(25.0), 40.0, 60.0, 120.0)
        for f in (0.0005, 0.001, 0.5, 1.0, 1.05, 1.1, 1.2, 1.3, 1.4, 1.5, 1.55, 1.6, 2.0)
        for t in near(evolution.main_sequence_lifetime(m) * f)],
    "spectral.rs::pseudo_voigt_profile": [(500.1, 500.0, s, g) for s in SPECIAL for g in SPECIAL],
}


def scalar_fns(file):
    """[(name, its parameters, its result)] of the file's landed public functions, which all take plain values and give one,
    several or a record of them: one that does not is an error, so that none goes without rows. SSE's private fits on f64s are
    among them, because a public result rounds their last bits away and the later modules build on them."""
    plain, out = {"f64", "u8", *ENUMS}, []
    for owner, trait, name, vis, params, ret, _ in R.fns(file):
        if file.startswith("sse/"):                                  # private all
            if name in emitter(file).NO_ROWS:
                continue
            params = [(p, {"&self": "GbCoeffs", "&GbCoeffs": "GbCoeffs"}.get(t, t)) for p, t in params]
            ret = {"Self": owner}.get(ret, ret)
            if ({t for _, t in params} - {"f64", "u8", "GbCoeffs", "&[f64;10]", "&Track", "&Event", "&SseOptions"}
                    or ret not in {"f64", *sse_giant.CELLS, *sse_hrdiag.RESULTS} and not ret.startswith("(f64")):
                raise ValueError(f"{file}::{name}: this emitter has no rows for {params} -> {ret}")
            out.append((f"{owner}::{name}" if owner else name, params, ret))
            continue
        if owner or trait or not MS.landed(file, name):
            continue
        params, ret = [(p, t.split("::")[-1]) for p, t in params], ret.split("::")[-1]
        if vis != "pub":
            if file == "sse.rs" and {t for _, t in params} == {"f64"} and ret in ("f64", "(f64,f64)"):
                out.append((name, params, ret))
            continue
        if file == "sse.rs" and name in sse_hrdiag.PUBLIC:
            out.append((name, params, ret))
            continue
        if not (all(t in plain for _, t in params) and (ret in plain | {"String", *RECORDS} or ret.startswith("(f64"))):
            raise ValueError(f"{file}::{name}: this emitter has no rows for {params} -> {ret}")
        out.append((name, params, ret))
    return out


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
        out += itertools.product(*(edges(p, t) for p, t in params))
    return list({tuple(map(repr, a)): a for a in out}.values())                # -0.0 and 0.0 are two arguments


def token(ty, v):
    return G.f(v) if ty == "f64" else G.i(v) if ty == "u8" else G.e(ty, v) if ty in ENUMS else G.s(v)


def emitter(file):
    """The emitter module of a private SSE file."""
    return {"sse/hrdiag.rs": sse_hrdiag, "sse/evolv.rs": sse_evolv}.get(file, sse_giant)


def inputs(params, a):
    """The input tokens of a row's arguments: a `gb` array is its nine cells, and coefficients are their metallicity."""
    out = []
    for (_, t), x in zip(params, a, strict=True):
        if t in ("&Track", "&Event", "&SseOptions"):
            out += sse_hrdiag.inputs(t, x)
        else:
            out += map(G.f, x) if isinstance(x, tuple) else [G.f(x) if t == "GbCoeffs" else token(t, x)]
    return out


def results(ret, v):
    """The output tokens of `v`: several values and a record come from the model as a tuple."""
    if ret in sse_giant.CELLS:
        return list(map(G.f, sse_giant.cells(v)))
    if ret in sse_hrdiag.RESULTS:
        return sse_hrdiag.results(ret, v)
    if ret in RECORDS:
        return [token(t, x) for t, x in zip(RECORDS[ret], v, strict=True)]
    return [G.f(x) for x in v] if ret.startswith("(") else [token(ret, v)]


def calls():
    """Every row to make: (file, function, parameters, result type, the model's function, its arguments)."""
    for file in FILES:
        if not MS.landed(file):
            continue
        if file.startswith("sse/"):
            for name, params, ret in scalar_fns(file):
                rest = tuple(p for p, t in params if t != "GbCoeffs")
                by = emitter(file)
                rows = by.args(name, rest, by.rng_of(name))
                yield file, name, params, ret, by.model(name), list({repr(a): a for a in rows}.values())
            continue
        model = importlib.import_module(f"model.{file.removesuffix('.rs')}")
        for name, params, ret in scalar_fns(file):
            if file == "sse.rs" and name in sse_hrdiag.PUBLIC:
                rows = sse_hrdiag.public(name, sse_hrdiag.rng_of(name))
                yield file, name, params, ret, sse_hrdiag.model(name, public=True), list({repr(a): a for a in rows}.values())
                continue
            if file == "sse.rs":
                yield file, name, params, ret, getattr(model, name), sse.args(name, [p for p, _ in params])
                continue
            rng = random.Random(f"{file}::{name}")
            named = [(MEANS.get(file, {}).get(p, p), t) for p, t in params]
            yield file, name, params, ret, getattr(model, name), grid(named, rng) + EXTRA.get(f"{file}::{name}", [])


def kind(ret, fn, args):
    """The function's parity class: what the model calls over its whole grid decides between B and C."""
    if ret != "f64" and ret not in {*RECORDS, *sse_giant.CELLS, *sse_hrdiag.RESULTS} and not ret.startswith("("):
        return "A"
    counts = {}
    num.count(num.CR, counts)
    for a in args:
        fn(*a)
        if counts:
            break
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
    golden = lambda f: f.removesuffix(".rs").replace("/", "_")
    out = {golden(f): G.Module(golden(f)) for f in FILES if MS.landed(f)}
    started = sse_evolv.start() if "sse_evolv" in out else None
    if "star" in out:
        star_rows(out["star"])
    for file, name, params, ret, fn, args in calls():
        c = kind(ret, fn, args)
        for a in args:
            out[golden(file)].row(f"{file}::{name}", c, inputs(params, a), results(ret, fn(*a)))
    if "sse_evolv" in out:
        sse_evolv.rows(out["sse_evolv"], out["sse"], started)
    return out
