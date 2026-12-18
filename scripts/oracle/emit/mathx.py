"""The golden module `math`: the primitives every formula goes through (src/mathx.cyr), under their Rust names.

Class C: exp, exp_m1, ln, log10, powf, powi. Arguments: the special values, the published hard-to-round cases, arguments at
which ganita's fast path gives up, exact results and ties, the ranges tara's formulas reach, and a sample of what the SSE
model really passes. Class B: sqrt. Class A: max, min and clamp with Rust's NaN rules (equal operands, zeros of either sign
included, give the second), is_nan and is_finite.
"""
import math
import random

import cr_verify as V
import golden as G
import mpfr_ref as M
from model import num

NAN, INF = math.nan, math.inf
EDGES = [0.0, -0.0, 1.0, -1.0, 2.0, 0.5, INF, -INF, NAN, 5e-324, -5e-324, 2.2250738585072014e-308, 1.7976931348623157e308,
         -1.7976931348623157e308]
# Wind runs and constant-mass stars whose arguments are sampled: (Z, M, ages in Myr, eta, most a function and star).
STARS = [(0.02, 1.0, [20000.0], 0.5, 120), (0.001, 5.0, [20000.0], 0.5, 80), (0.03, 20.0, [20000.0], 0.5, 80),
         (0.0001, 60.0, [20000.0], 0.5, 80), (0.02, 3.0, [100.0, 350.0, 377.0, 440.0, 500.0], 0.0, 80)]


def logged():
    """{function: sorted distinct arguments} of STARS."""
    seen = {}
    for star in STARS:
        for name, args in V.sse_log(star).items():
            seen.setdefault(name, set()).update(args)
    num.use(num.CR)
    return {n: sorted(s, key=lambda a: tuple(M.bits(v) if isinstance(v, float) else v for v in a)) for n, s in seen.items()}


def emit():
    m = G.Module("math")
    rng = random.Random(4101)
    real = logged()

    def ten(lo, hi):
        """10^u for u uniform in [lo, hi], the same on every host."""
        return M.pow(10.0, rng.uniform(lo, hi))

    def unary(rust, key, ref, xs):
        for x in dict.fromkeys(M.bits(x) for x in xs + [a[0] for a in real.get(key, [])]):
            x = M.from_bits(x)
            m.row(rust, "C", [G.f(x)], [G.f(ref(x))])
    dispatch = {k: [M.from_bits(b) if isinstance(b, int) else tuple(map(M.from_bits, b)) for b in v]
                for k, v in V.DISPATCH.items()}
    hard = V.HARD_EXP + [-h for h in V.HARD_EXP]
    unary("f64::exp", "exp", M.exp, EDGES + V.SPECIALS + hard + dispatch["exp"]
          + [709.782712893384, 709.7827128933841, -745.1332191019411, -745.1332191019412, -708.3964185322641]
          + [rng.uniform(-40.0, 40.0) for _ in range(150)] + [-0.5 * (x * x) for x in (rng.uniform(0.0, 12.0) for _ in range(100))])
    unary("f64::exp_m1", "expm1", M.expm1, EDGES + V.SPECIALS + hard + dispatch["expm1"]
          + [ten(-12.0, 2.85) for _ in range(250)] + [-ten(-12.0, 1.5) for _ in range(50)])
    unary("f64::ln", "ln", M.log, EDGES + V.SPECIALS + V.HARD_LN + dispatch["ln"]
          + [ten(-6.0, 6.0) for _ in range(150)] + [1.0 + ten(-15.0, 0.0) for _ in range(100)])
    unary("f64::log10", "log10", M.log10, EDGES + V.SPECIALS + dispatch["log10"]
          + [M.from_decimal(f"1e{k}") for k in range(-30, 31)] + [ten(-8.0, 8.0) for _ in range(150)])

    pairs = [(x, y) for x in EDGES + [10.0, -2.0, 1.5] for y in EDGES + [3.0, -3.0, 2.5, 1.0 / 3.0, 9007199254740993.0]]
    pairs += V.HARD_POW + dispatch["pow"] + [(3 * 2.0 ** -215, 5.0), (9 * 2.0 ** -430, 2.5), (0.5, 1074.0), (0.5, 1075.0)]
    pairs += [(float(a * a), y) for a in (3, 5, 7, 11, 101, 65535) for y in (0.5, 1.5, 2.5, -0.5)]
    pairs += [(10.0, rng.uniform(-12.0, 12.0)) for _ in range(100)]
    pairs += [(ten(-2.0, 2.4), rng.uniform(-20.0, 20.0)) for _ in range(200)] + real["pow"]
    for x, y in dict.fromkeys((M.bits(x), M.bits(y)) for x, y in pairs):
        x, y = M.from_bits(x), M.from_bits(y)
        m.row("f64::powf", "C", [G.f(x), G.f(y)], [G.f(M.pow(x, y))])

    powers = [(x, n) for n in M.POWI_N for x in EDGES + [10.0, -1.5] + [
        (1 if rng.random() < 0.8 else -1) * M.pow(2.0, rng.uniform(-900.0, 900.0) / abs(n)) for _ in range(25)]]
    for b, n in dict.fromkeys((M.bits(x), n) for x, n in powers + [(3 * 2.0 ** -215, 5)] + real["powi"]):
        x = M.from_bits(b)
        m.row("f64::powi", "C", [G.f(x), G.i(n)], [G.f(M.powi(x, n))])

    for x in EDGES + [ten(-300.0, 300.0) for _ in range(60)] + [4.0, 3.0, 5772.0]:
        m.row("f64::sqrt", "B", [G.f(x)], [G.f(num.sqrt(x))])
    for x in EDGES:
        m.row("f64::is_nan", "A", [G.f(x)], [G.i(x != x)])
        m.row("f64::is_finite", "A", [G.f(x)], [G.i(math.isfinite(x))])
        for y in EDGES:
            m.row("f64::max", "A", [G.f(x), G.f(y)], [G.f(num.max_(x, y))])
            m.row("f64::min", "A", [G.f(x), G.f(y)], [G.f(num.min_(x, y))])
    for lo, hi in ((0.0, 1.0), (-0.0, 0.0), (0.0, 0.0), (0.4, 2.5), (-INF, INF), (1.2, 5.0), (0.0001, 0.03), (-1.0, -0.0)):
        for x in EDGES + [lo, hi, 0.02, 0.01, 1.2, 4.999]:
            m.row("f64::clamp", "A", [G.f(x), G.f(lo), G.f(hi)], [G.f(num.clamp(x, lo, hi))])
    return m
