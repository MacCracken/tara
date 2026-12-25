"""Verify ganita's correctly rounded tier against MPFR over tara's arguments, bit for bit (probe P2; D10, ADR 003).

    python3 -I -B scripts/oracle/cr_verify.py                  # the full run, for the record: ELF, aarch64, PE
    python3 -I -B scripts/oracle/cr_verify.py --quick          # routine: about a tenth of the arguments
    python3 -I -B scripts/oracle/cr_verify.py --only pow,powi  # some functions
    python3 -I -B scripts/oracle/cr_verify.py --targets elf    # of elf, aarch64 (qemu), pe (wine)
    python3 -I -B scripts/oracle/cr_verify.py --quick --tamper ln    # self-test: must report a mismatch and exit 1

Exit status 1 on any mismatch, fast/full disagreement, signalling NaN let through, cross-target difference, or a function
that never left its fast path; 2 on a build or run failure.

The functions are the five tara calls, by their public names (`ganita_f64_{exp,expm1,ln,log10,pow}_cr`, from the pinned
lib/ganita.cyr), and tara's own `_tara_powi(x, n)` (src/mathx.cyr), which is also compared with `pow_cr(x, n)`. For each:
- the full result against MPFR (mpfr_ref.py; powi also against the exact rational power, rounded once);
- the accurate path forced (`_gcr_cr_<f>_acc`) on a sample and on every special and hard case;
- the fast path (`_gcr_cr_<f>_fast`) against the full result wherever its own rounding test passes;
- a quiet NaN for a signalling one;
- the same bits and flags on every target.

The argument families are ganita 1.5.0's scripts/oracle/cr_verify.py's (kimiya's, rasayan's and mastishk's before it),
seeded and deterministic, cut to a total per function with every special, hard and fast-path-failing case kept, plus
tara's own: the ranges its call sites reach, from the spec's formulas and its coefficient tables; and the arguments SSE
really passes, logged by the model over sse_ref.py's stars (88 wind runs to 20 Gyr and 92 constant-mass stars, 12 ages each).

References are computed in parallel; the targets run one at a time, so wine and qemu never overlap.
"""
import array
import math
import multiprocessing
import os
import random
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import mpfr_ref as M  # noqa: E402
import rustsrc as R  # noqa: E402

ROOT = HERE.parents[1]
WORK = ROOT / "build" / "cr-verify"
INF, NAN = math.inf, math.nan
fb, bits = M.from_bits, M.bits
LN2 = math.log(2.0)

# name → (driver id, MPFR reference, argument words). powi's second word is the integer n.
FUNCS = {"exp": (0, M.exp, 1), "expm1": (1, M.expm1, 1), "ln": (2, M.log, 1), "log10": (3, M.log10, 1),
         "pow": (4, M.pow, 2), "powi": (5, M.powi, 2)}
TARGET = 250_000         # arguments per function from the shared families, after the cut
N_ACC = 20_000
QUICK = 10
FORCED = ("special+hard",)


# ── the shared families (ganita 1.5.0) ──────────────────────────────────────────────────────────────────────────────

def ulps(x, k):
    """x moved k ulps along the ordered bit line, staying finite."""
    b = bits(x)
    o = (b if b < (1 << 63) else -(b & ((1 << 63) - 1))) + k
    y = fb(o if o >= 0 else ((-o) | (1 << 63)))
    return y if math.isfinite(y) else x


def binade_uniform(rng, n, emin, emax, signs=(1, -1)):
    out = []
    for _ in range(n):
        e = rng.randint(emin, emax)
        if e < -1022:
            k = e + 1074
            x = fb((1 << k) | rng.randrange(0, 1 << k))
        else:
            x = fb(((e + 1023) << 52) | rng.randrange(0, 1 << 52))
        out.append(rng.choice(signs) * x)
    return out


def around(x, k):
    return [ulps(x, d) for d in range(-k, k + 1)]


SPECIALS = [0.0, -0.0, INF, -INF, NAN, fb(1), -fb(1), fb(0x0010000000000000), -fb(0x0010000000000000),
            fb(0x7FEFFFFFFFFFFFFF), -fb(0x7FEFFFFFFFFFFFFF), 1.0, -1.0, 2.0, 0.5, 10.0, 0.1, -0.1,
            fb(0x000FFFFFFFFFFFFF), 2.0 ** -54, -2.0 ** -54, 2.0 ** -53, -2.0 ** -53, 2.0 ** -30, -2.0 ** -30,
            2.0 ** -6, -2.0 ** -6, 708.0, -708.0, 307.0, -307.0]


def _b2f(mant, e, neg=False):
    ip, fp = mant.split(".")
    x = float(Fraction(int(ip + fp, 2), 2 ** len(fp)) * Fraction(2) ** e)
    return -x if neg else x


# Lefèvre and Muller (2003), Tables 4 and 5: the hardest-to-round arguments of exp and ln.
HARD_EXP = [
    _b2f("1.1110110100110001100011101111101101100010011111101010", -27, True),
    _b2f("1.0100000000000000000000000000000000000000000000110010", -46, True),
    _b2f("1.0000000000000000000000000000000000000000000000000001", -51, True),
    _b2f("1.1111111111111111111111111111111111111111111111111111", -53),
    _b2f("1.1111111111111111111111111111111111111111111110000000", -46),
    _b2f("1.0001111111111111111111111111111111111111111110101111", -45),
    _b2f("110.00001111010100101111001101111010111011001111110100", 0)]
HARD_LN = [
    _b2f("1.1110101001110001110110000101110011101110000000100000", -509),
    _b2f("1.1001010001110110111000110000010011001101011111000111", -384),
    _b2f("1.0010011011101001110001001101001100100111100101100000", -232),
    _b2f("1.0110000100111001010101011101110010000000001011111000", -35),
    _b2f("1.0110001010101000100001100001001101100010100110110110", 678)]
# Hubrecht, Jeannerod and Zimmermann (ARITH 2023): pow cases libraries misrounded.
HARD_POW = [tuple(map(float.fromhex, p)) for p in (
    ("0x1.0fbcd29b56829p-1", "0x1.57347b643eac2p-1"), ("0x1.30b3e414e3d3bp-1", "0x1.a6c0a38da8066p-1"),
    ("0x1.470574d68e0afp+1", "0x1.02e0706205c0ep+1"), ("0x1.f80b060553772p-1", "0x1.99cp+13"),
    ("0x1.524ebae943097p+1", "0x1.ep-2"))]
# ganita 1.5.0's gen_crmath_tests.DISPATCH: arguments at which the fast path's rounding test fails.
DISPATCH = {
    "exp": [0xC0705860D9AED362, 0xC05FF94124F01458, 0x4059B6BA4C833F80, 0xC08632617B0130AB],
    "expm1": [0xBFD76917731CD220, 0xBFE0D7CE207472F8, 0xBF784214FC853100, 0xBF814C3F73D98B00],
    "ln": [0x3FEFFB95B7976D1D, 0x3FEFEBC2042F6F9C, 0x3FEFFBC87EDDBDC0, 0x00043E5DA48CE884],
    "log10": [0x3FEFF83AB22AD8A5, 0x3FEFF9CACCC3DD76, 0x3FEFF97723FCB25C, 0x0003A46A1E4ECFB7],
    "pow": [(0x3FF0B47BB3D1BC0B, 0xC00B0E06BD68E740), (0x3FE002CF4274F148, 0xC021CF3203936037),
            (0x3FF183F50151196E, 0x401B76692BA3FE90), (0xBFFBE7E98BF23BEC, 0x401C000000000000)]}


def _last_true(pred, lo, hi):
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (mid, hi) if pred(mid) else (lo, mid)
    return fb(lo)


def limits():
    """exp's and expm1's ends, from MPFR by bisection."""
    return {"OVF": _last_true(lambda b: M.exp(fb(b)) < INF, bits(700.0), bits(720.0)),
            "UNF": _last_true(lambda b: M.exp(fb(b)) > 0.0, bits(-740.0), bits(-750.0)),
            "M1_OVF": _last_true(lambda b: M.expm1(fb(b)) < INF, bits(700.0), bits(720.0)),
            "M1": _last_true(lambda b: M.expm1(fb(b)) > -1.0, bits(-30.0), bits(-40.0))}


def args_exp(rng, lim):
    red = [ulps((rng.randint(-550_000, 524_000) + h) * LN2 / 512, rng.randint(-3, 3))
           for _ in range(30_000) for h in (0.5, 0.0)]
    return [("special+hard", SPECIALS + HARD_EXP + [-h for h in HARD_EXP]),
            ("binade-uniform", binade_uniform(rng, 300_000, -1074, 9)),
            ("[-700,700]", [rng.uniform(-700.0, 700.0) for _ in range(50_000)]),
            ("[-1,1]", [rng.uniform(-1.0, 1.0) for _ in range(50_000)]),
            ("subnormal results", [rng.uniform(lim["UNF"] - 0.01, -708.0) for _ in range(60_000)]),
            ("thresholds", around(lim["OVF"], 2000) + around(lim["UNF"], 2000) + around(-708.3964185322641, 2000)),
            ("tiny |x|", [math.copysign(2.0 ** rng.uniform(-60, -25), rng.random() - 0.5) for _ in range(40_000)]),
            ("reduction edges", red)]


def args_expm1(rng, lim):
    red = [ulps(rng.randint(-30_000, 30_000) * LN2 / 512, rng.randint(-3, 3)) for _ in range(40_000)]
    return [("special+hard", SPECIALS + HARD_EXP + [-h for h in HARD_EXP]),
            ("binade-uniform", binade_uniform(rng, 300_000, -1074, 9)),
            ("[-40,40]", [rng.uniform(-40.0, 40.0) for _ in range(50_000)]),
            ("[-1,1]", [rng.uniform(-1.0, 1.0) for _ in range(50_000)]),
            ("near 0", [math.copysign(2.0 ** rng.uniform(-60, -6), rng.random() - 0.5) for _ in range(100_000)]
             + around(2.0 ** -6, 2000) + around(-2.0 ** -6, 2000)),
            ("the ends", around(lim["M1"], 3000) + around(lim["M1_OVF"], 1000)),
            ("k·ln2/512", red)]


def args_log(rng, lim):
    edges = []
    for _ in range(40_000):     # the 512-entry table's interval edges, in random binades
        b = 0x3FE7FC0000000000 + rng.randrange(0, 512) * (1 << 43) + rng.randint(-4, 4)
        b = (b & 0x000FFFFFFFFFFFFF) | (((b >> 52) + rng.randint(-1021, 1022)) << 52)
        if 0 < b < 0x7FF0000000000000:
            edges.append(fb(b))
    return [("special+hard", SPECIALS + HARD_LN + [-2.5]),
            ("powers of 10", [ulps(10.0 ** k, d) for k in range(-30, 31) for d in range(-50, 51)]),
            ("binade-uniform", binade_uniform(rng, 300_000, -1074, 1023, signs=(1,))),
            ("near 1", [rng.uniform(1 - 2.0 ** -6, 1 + 2.0 ** -6) for _ in range(100_000)] + around(1.0, 3000)),
            ("subnormal x", [fb(rng.randrange(1, 1 << 52)) for _ in range(30_000)]),
            ("table edges", edges)]


def args_pow(rng, lim):
    def pos():
        return binade_uniform(rng, 1, -1074, 1023, signs=(1,))[0]

    def t_over(lo, hi, n, xgen):
        out = []
        for _ in range(n):
            x = xgen()
            if x != 1.0:
                out.append((x, rng.uniform(lo, hi) / M.log(x)))
        return out
    xs = [0.0, -0.0, 1.0, -1.0, INF, -INF, NAN, 0.5, -0.5, 2.0, -2.0, fb(1), -fb(1), 1.5, -1.5, SPECIALS[9], -SPECIALS[9],
          10.0, -10.0]
    ys = [0.0, -0.0, 1.0, -1.0, 2.0, -2.0, 3.0, -3.0, 0.5, -0.5, 2.5, -2.5, INF, -INF, NAN, SPECIALS[9], -SPECIALS[9],
          2.0 ** 53, 2.0 ** 53 - 1, 1e-300, 1075.0, -1075.0]
    exact = [(math.ldexp(1.0, max(e, -1074)), y) for e in range(-1080, 1024) for y in (0.5, 1.5, 3.0, -0.5, 0.25, 1.25)]
    for m in (3, 5, 7, 9, 15, 25, 27, 81, 125, 243, 3 ** 10, 3 ** 20, 5 ** 22):
        exact += [(math.ldexp(float(m), e), s * float(n)) for e in range(-900, 900, 61) for n in range(1, 41)
                  for s in (1, -1)]
    exact += [(3 * 2.0 ** -215, 5.0), (9 * 2.0 ** -430, 2.5), (0.5, 1074.0), (2.0, -1075.0), (10.0, 22.0), (10.0, 23.0)]
    for _ in range(20_000):     # perfect squares and cubes at the half-integer exponents and at 1/3
        a, e = rng.randrange(1, 1 << 17), rng.randint(-300, 300)
        exact.append((math.ldexp(float(a * a), 2 * e), rng.choice((0.5, 1.5, 2.5, -0.5))))
        exact.append((math.ldexp(float(a ** 3), 3 * e), 1.0 / 3.0))
    return [("special+hard", [(x, y) for x in xs for y in ys] + HARD_POW),
            ("|y ln x| <= 745", t_over(-745.0, 709.0, 200_000, pos)),
            ("subnormal results", t_over(-745.2, -708.3, 50_000, pos)),
            ("overflow end", t_over(700.0, 709.8, 40_000, pos)),
            ("x near 1", t_over(-745.0, 709.0, 80_000, lambda: 1.0 + math.copysign(2.0 ** rng.uniform(-52, -1),
                                                                                  rng.random() - 0.5))),
            ("negative x, integer y", [(-binade_uniform(rng, 1, -60, 60, signs=(1,))[0], float(rng.randint(-40, 40)))
                                       for _ in range(30_000)]),
            ("exact and midpoint", exact)]


def args_powi(rng, lim):
    ends = [x for x in SPECIALS if x == x] + [NAN]
    return [("special+hard", [(x, n) for x in ends for n in M.POWI_N] + [(3 * 2.0 ** -215, 5)]),
            ("in range", [(s * 2.0 ** (rng.uniform(-1070.0, 1023.0) / abs(n)), n) for n in M.POWI_N
                          for _ in range(15_000) for s in (rng.choice((1.0, 1.0, -1.0)),)])]


# ── tara's own families ─────────────────────────────────────────────────────────────────────────────────────────────

def mass(rng):
    """A mass in solar masses as SSE meets it: log-uniform over 0.01 … 300."""
    return 10.0 ** rng.uniform(-2.0, 2.4771)


def metal(rng):
    return rng.choice((1e-4, 3e-4, 1e-3, 4e-3, 8e-3, 0.02, 0.03, 10.0 ** rng.uniform(-4.0, -1.5228)))


def tara_exponents():
    """The exponents tara raises a mass, a luminosity, a radius or a ratio to: the spec's literal ones, and the range of
    its coefficient-table ones."""
    lits = sorted({abs(M.from_decimal(t)) for f in R.FILES for ts in R.float_literals(f).values() for t in ts})
    return [x for x in lits if 0.01 <= x <= 60.0] + [2.0 / 3.0, 1.0 / 3.0, 5.0 / 3.0]


def tara_exp(rng):
    return [("gaussian −x²/2", [-0.5 * rng.uniform(0.0, 12.0) ** 2 for _ in range(40_000)]),
            ("Planck hc/λkT", [10.0 ** rng.uniform(-1.0, 2.86) for _ in range(40_000)]),
            ("triple-alpha −44.027/T8", [-44.027 / 10.0 ** rng.uniform(-1.3, 1.5) for _ in range(30_000)]),
            ("SSE a·M", [rng.uniform(-20.0, 20.0) * mass(rng) / 10.0 for _ in range(60_000)]),
            ("SSE ±tau³", [rng.uniform(-8.0, 8.0) ** 3 for _ in range(30_000)])]


def tara_expm1(rng):
    return [("Planck hc/λkT", [10.0 ** rng.uniform(-12.0, 2.86) for _ in range(150_000)])]


def tara_ln(rng):
    return [("M/12, r ratios", [mass(rng) / 12.0 for _ in range(50_000)]
             + [10.0 ** rng.uniform(-6.0, 6.0) for _ in range(70_000)]),
            ("just above 1", [1.0 + 10.0 ** rng.uniform(-15.0, 0.0) for _ in range(40_000)]),
            ("RGB fit", [rng.uniform(1.0, 1000.0) for _ in range(40_000)])]


def tara_log10(rng):
    return [("Z / Z_SUN and Z", [z / d for _ in range(40_000) for z in (metal(rng),) for d in (0.02, 1.0)]),
            ("T_eff", [10.0 ** rng.uniform(2.0, 6.0) for _ in range(40_000)]),
            ("L, R, M, d", [10.0 ** rng.uniform(-8.0, 8.0) for _ in range(60_000)]),
            ("ratios near 1", [1.0 + math.copysign(10.0 ** rng.uniform(-15.0, -0.1), rng.random() - 0.5)
                               for _ in range(40_000)])]


def tara_pow(rng):
    es = tara_exponents()
    return [("M^a, the spec's exponents", [(mass(rng), rng.choice((1, 1, -1)) * rng.choice(es)) for _ in range(120_000)]),
            ("M^b(Z), table exponents", [(mass(rng), rng.uniform(-20.0, 60.0)) for _ in range(60_000)]),
            ("L^a, R^a", [(10.0 ** rng.uniform(-6.0, 7.0), rng.choice(es)) for _ in range(50_000)]),
            ("10^x", [(10.0, rng.uniform(-12.0, 12.0)) for _ in range(50_000)]),
            ("T^a (nuclear rates)", [(10.0 ** rng.uniform(5.0, 9.5), rng.choice((-3.5, 0.25, 4.0, 16.7, -1 / 3, -2 / 3)))
                                     for _ in range(30_000)]),
            ("(flux/σ)^¼", [(10.0 ** rng.uniform(5.0, 22.0), 0.25) for _ in range(40_000)])]


def tara_powi(rng):
    ns = [n for f in R.FILES for _, n in R.powi_exponents(f)]
    return [("M, R, tau at the spec's n", [(x, rng.choice(ns)) for _ in range(40_000) for x in
                                           (mass(rng), rng.uniform(0.0, 1.0), rng.uniform(-8.0, 8.0))]),
            ("T⁴", [(10.0 ** rng.uniform(2.0, 6.0), 4) for _ in range(20_000)])]


SHARED = {"exp": args_exp, "expm1": args_expm1, "ln": args_log, "log10": args_log, "pow": args_pow, "powi": args_powi}
OWN = {"exp": tara_exp, "expm1": tara_expm1, "ln": tara_ln, "log10": tara_log10, "pow": tara_pow, "powi": tara_powi}


def sse_log(job):
    """{function: arguments} the SSE model passes while evolving one star: every distinct one, or an even sample of `cap`."""
    from model import evolv, giant, hrdiag, num, sse
    z, m, ages, eta, cap = job
    seen = {}
    num.log(num.CR, seen)
    c, opts = giant.GbCoeffs(z), sse.SseOptions(reimers_eta=eta)
    if eta > 0:
        evolv.evolve(c, 1, m, [ages[-1]], opts)
    else:
        for a in ages:
            hrdiag.evolve(c, m, a, opts)
    out = {}
    for name, args in seen.items():
        args = sorted(args, key=lambda a: tuple(bits(v) if isinstance(v, float) else v for v in a))
        out["pow" if name == "powf" else name] = args[::max(1, len(args) // cap)]
    return out


def sse_arguments(pool, quick):
    """{function: sorted distinct arguments} over sse_ref.py's two grids of stars."""
    import sse_ref
    jobs = []
    for masses, eta in ((sse_ref.WIND_M, 0.5), (sse_ref.CONST_M, 0.0)):
        rows = sse_ref.grid(masses)
        stars = [rows[i:i + 12] for i in range(0, len(rows), 12)]
        jobs += [(s[0][0], s[0][1], [r[2] for r in s], eta, 3000) for s in (stars[::11] if quick else stars)]
    merged = {}
    for got in pool.imap_unordered(sse_log, jobs, chunksize=2):
        for name, args in got.items():
            merged.setdefault(name, set()).update(args)
    return {n: sorted((a if len(a) == 2 else a[0] for a in s), key=lambda a: (bits(a[0]), a[1]) if isinstance(a, tuple)
                      else (bits(a), 0)) for n, s in merged.items()}


def cut(rng, sections, total):
    """Every forced section whole, and a fixed sample of the rest, to about `total` arguments."""
    whole = sum(len(s) for t, s in sections if t in FORCED)
    rest = sum(len(s) for t, s in sections if t not in FORCED)
    keep = min(1.0, max(0, total - whole) / rest) if rest else 1.0
    return [(t, s if t in FORCED or keep == 1.0 else
             [s[i] for i in sorted(rng.sample(range(len(s)), max(1, int(len(s) * keep))))]) for t, s in sections]


def prepare(job):
    """(sections, arguments, references, accurate-path arguments, their references) of one function: one worker each."""
    name, quick, logged = job
    k = list(FUNCS).index(name)
    shared = SHARED[name](random.Random(1001 + k), limits())
    disp = [tuple(map(fb, a)) if isinstance(a, tuple) else fb(a) for a in DISPATCH.get(name, [])]
    shared[0] = (shared[0][0], shared[0][1] + disp)
    shared = cut(random.Random(2001 + k), shared, TARGET // (QUICK if quick else 1))
    own = [(f"tara: {t}", s) for t, s in OWN[name](random.Random(7001 + k))]
    own = cut(random.Random(2101 + k), own, sum(len(s) for _, s in own) // (QUICK if quick else 1))
    sections, xs = [], []
    for t, s in shared + own + [("SSE's own arguments", logged)]:
        sections.append((t, len(xs), len(xs) + len(s)))
        xs += s
    acc = [] if name == "powi" else shared[0][1] + [xs[i] for i in random.Random(77).sample(
        range(len(xs)), min(N_ACC // (QUICK if quick else 1), len(xs)))]
    ref = FUNCS[name][1]

    def want(args):
        return array.array("Q", (bits(ref(*a) if isinstance(a, tuple) else ref(a)) for a in args)).tobytes()
    # powi's own second reference: the exact rational power, rounded once, wherever it is in range.
    exact = 0
    if name == "powi":
        for x, n in xs[::7 if quick else 3]:
            if math.isfinite(x) and x != 0 and abs(M.powi(x, n)) < INF:
                exact += 1
                if not M.same(M.powi(x, n), M.round_exact(Fraction(x) ** n)):
                    raise AssertionError(f"MPFR's pow({x!r}, {n}) is not the exact power rounded once")
    return name, sections, xs, want(xs), acc, want(acc), exact


# ── the driver ──────────────────────────────────────────────────────────────────────────────────────────────────────

PROBE = '''# GENERATED by scripts/oracle/cr_verify.py; the script rewrites it on every run.
include "src/mathx.cyr"

# Reads job.bin (u64 words: function id, mode, n, then n arguments, two words each for pow and powi) and writes res.bin:
# per argument the result, the fast path's result, and one byte, 1 if the fast path's rounding test passed. Mode 1 gives
# the accurate path's result instead.
const CRV_TAMPER = TAMPER_ID;

# (full result, fast result, fast flag) at (x, w): w is pow's y as bits, or powi's integer n.
fn crv_run(fid, mode, x: f64, w): (f64, f64, i64) {
    var y: f64 = w;
    var r: f64 = 0.0;
    if (mode == 1) {
        if (fid == 0) { r = _gcr_cr_exp_acc(x); }
        if (fid == 1) { r = _gcr_cr_expm1_acc(x); }
        if (fid == 2) { r = _gcr_cr_ln_acc(x); }
        if (fid == 3) { r = _gcr_cr_log10_acc(x); }
        if (fid == 4) { r = _gcr_cr_pow_acc(x, y); }
        return (r, r, 0);
    }
    if (fid == 0) { r = ganita_f64_exp_cr(x); var a, ao = _gcr_cr_exp_fast(x); return (r, a, ao); }
    if (fid == 1) { r = ganita_f64_expm1_cr(x); var b, bo = _gcr_cr_expm1_fast(x); return (r, b, bo); }
    if (fid == 2) { r = ganita_f64_ln_cr(x); var c, co = _gcr_cr_ln_fast(x); return (r, c, co); }
    if (fid == 3) { r = ganita_f64_log10_cr(x); var d, do_ = _gcr_cr_log10_fast(x); return (r, d, do_); }
    if (fid == 5) {
        r = _tara_powi(x, w);
        var full: f64 = ganita_f64_pow_cr(x, f64_from(w));       # in the fast path's place, so that the two are compared
        return (r, full, 1);
    }
    r = ganita_f64_pow_cr(x, y);
    var e, eo = _gcr_cr_pow_fast(x, y);
    return (r, e, eo);
}

fn main(): i64 {
    alloc_init();
    var size = 0;
    var buf = file_read_whole("job.bin", &size);
    if (buf <= 0 || size < 32) { return 4; }
    var fid = load64(buf);
    var mode = load64(buf + 8);
    var n = load64(buf + 16);
    var words = 1;
    if (fid >= 4) { words = 2; }
    if (size != 8 * (3 + words * n)) { return 2; }
    var out = alloc(17 * n + 8);
    if (out == 0) { return 3; }
    var i = 0;
    while (i < n) {
        var at = buf + 24 + 8 * words * i;
        var x: f64 = load64(at);
        var w = 0;
        if (words == 2) { w = load64(at + 8); }
        var r, f, ok = crv_run(fid, mode, x, w);
        store64(out + 8 * i, load64(&r));
        store64(out + 8 * n + 8 * i, load64(&f));
        store8(out + 16 * n + i, ok);
        if (fid == CRV_TAMPER && i == n / 2) { store64(out + 8 * i, load64(out + 8 * i) ^ 1); }
        i = i + 1;
    }
    if (file_write_all("res.bin", out, 17 * n) != 17 * n) { return 5; }
    return 0;
}

var crv_status = main();
sys_exit_group(crv_status);
'''

TARGETS = {"elf": ([], "probe", []), "aarch64": (["--aarch64"], "probe-aarch64", ["qemu-aarch64"]),
           "pe": (["--win"], "probe.exe", ["wine"])}


def build(targets, tamper):
    src = WORK / "probe.cyr"
    src.write_text(PROBE.replace("TAMPER_ID", str(tamper)), encoding="utf-8")
    for t in targets:
        flags, out, _ = TARGETS[t]
        r = subprocess.run(["cyrius", "build", *flags, str(src), str(WORK / out)], cwd=ROOT, capture_output=True, text=True)
        log = r.stdout + r.stderr
        if r.returncode or any(w in log.lower() for w in ("warning", "error", "refused")):
            print(log)
            print(f"cr_verify: the driver did not build cleanly for {t}")
            sys.exit(2)


def run(target, fid, mode, args):
    """(results, fast results, flags) of the driver on one target; a short or missing result file is a failure."""
    _, out, runner = TARGETS[target]
    n = len(args)
    job = array.array("Q", (fid, mode, n))
    for a in args:
        if isinstance(a, tuple):
            job.append(bits(a[0]))
            job.append(a[1] & (1 << 64) - 1 if isinstance(a[1], int) else bits(a[1]))
        else:
            job.append(bits(a))
    (WORK / "job.bin").write_bytes(job.tobytes())
    res = WORK / "res.bin"
    res.unlink(missing_ok=True)
    r = subprocess.run([*runner, str(WORK / out)], cwd=WORK, capture_output=True, env=dict(os.environ, WINEDEBUG="-all"))
    if r.returncode or not res.exists() or res.stat().st_size != 17 * n:
        print(r.stdout[-1000:], r.stderr[-1000:])
        print(f"cr_verify: the driver failed on {target} (exit {r.returncode})")
        sys.exit(2)
    data = res.read_bytes()
    res.unlink()
    words = array.array("Q")
    words.frombytes(data[:16 * n])
    return words[:n], words[n:], data[16 * n:]


def alike(a, b):
    """Identical bits, or both NaN."""
    return a == b or ((a & 0x7FFFFFFFFFFFFFFF) > 0x7FF0000000000000 and (b & 0x7FFFFFFFFFFFFFFF) > 0x7FF0000000000000)


def loud(name, target):
    """The calls with a signalling NaN whose answer on `target` is no quiet NaN, which IEEE 754-2019 (6.2) asks for whatever
    the other argument is: ganita 1.5.0 gave 1 for pow(sNaN, 0) and pow(1, sNaN). MPFR has no signalling NaN."""
    asked = []
    for sn in (fb(0x7FF0000000000001), fb(0xFFF7FFFFFFFFFFFF)):
        asked += {"pow": [(sn, 0.0), (sn, -0.0), (1.0, sn), (sn, 2.0), (2.0, sn)], "powi": [(sn, 2), (sn, 3)]}.get(name, [sn])
    return [(x, g) for x, g in zip(asked, run(target, FUNCS[name][0], 0, asked)[0]) if g & 0x7FF8000000000000 != 0x7FF8000000000000]


def main():
    argv = sys.argv[1:]
    opt = {k: argv[argv.index(k) + 1] for k in ("--only", "--targets", "--tamper") if k in argv}
    quick = "--quick" in argv
    names = opt["--only"].split(",") if "--only" in opt else list(FUNCS)
    targets = opt["--targets"].split(",") if "--targets" in opt else ["elf", "aarch64", "pe"]
    known = {"--quick", *opt, *opt.values()}
    if any(a not in known for a in argv) or any(n not in FUNCS for n in names) or any(t not in TARGETS for t in targets):
        print(__doc__.split("\n\n")[1])
        return 2
    used = {n for f in R.FILES for _, n in R.powi_exponents(f)}
    if used != set(M.POWI_N):
        print(f"cr_verify: the spec's powi exponents are {sorted(used)}, not mpfr_ref.POWI_N")
        return 1
    t0 = time.time()
    WORK.mkdir(parents=True, exist_ok=True)
    M.self_checks()
    failed = False
    with multiprocessing.Pool(min(6, os.cpu_count() or 1)) as pool:
        logged = sse_arguments(pool, quick)
        jobs = pool.imap(prepare, [(n, quick, logged.get(n, [])) for n in names])
        build(targets, FUNCS[opt["--tamper"]][0] if "--tamper" in opt else -1)
        print(f"cr_verify: {'quick' if quick else 'full'}; MPFR {M.VERSION}; targets {', '.join(targets)}"
              + (f"; TAMPERED: {opt['--tamper']}" if "--tamper" in opt else ""))
        for name, sections, xs, want, acc, want_acc, exact in jobs:
            fid = FUNCS[name][0]
            wants, waccs = array.array("Q"), array.array("Q")
            wants.frombytes(want)
            waccs.frombytes(want_acc)
            first = None
            for t in targets:
                got, fast, flags = run(t, fid, 0, xs)
                gacc = run(t, fid, 1, acc)[0] if acc else array.array("Q")
                bad = [i for i in range(len(xs)) if not alike(got[i], wants[i])]
                bacc = [i for i in range(len(acc)) if not alike(gacc[i], waccs[i])]
                bfast = [i for i in range(len(xs)) if flags[i] and not alike(fast[i], got[i])]
                for tag, idx, args, g, w in (("MISMATCH", bad, xs, got, wants), ("ACCURATE PATH", bacc, acc, gacc, waccs),
                                             ("FAST/FULL", bfast, xs, fast, got)):
                    for i in idx[:5]:
                        print(f"  {tag} {name} at {args[i]!r} on {t}: {g[i]:016x}, want {w[i]:016x}")
                slow = len(xs) - sum(flags)
                cross = 0
                if first:
                    cross = sum(a != b for a, b in zip(got, first[0])) + sum(a != b for a, b in zip(gacc, first[1])) \
                        + sum(a != b for a, b in zip(flags, first[2]))
                first = first or (got, gacc, flags)
                if name != "powi" and not slow:
                    print(f"  {name} never left its fast path on {t}")
                noisy = loud(name, t)
                for x, g in noisy:
                    print(f"  SIGNALLING NaN {name} at {x!r} on {t}: {g:016x}, want a quiet NaN")
                failed |= bool(bad or bacc or bfast or cross or noisy or (name != "powi" and not slow))
                print(f"{name:6} {t:8} {len(xs):9,} args, {len(bad)} mismatches; accurate path {len(acc):,}, {len(bacc)}; "
                      f"fast path {len(bfast)} differ, fell back {slow:,}; {cross} differ from {targets[0]}")
            own = sum(b - a for t, a, b in sections if t.startswith("tara:"))
            sse = sum(b - a for t, a, b in sections if t.startswith("SSE"))
            print(f"       {own:,} of them tara's own ranges, {sse:,} logged from SSE" + (f"; {exact:,} also against the exact rational power"
                                                               if exact else ""))
    print(f"cr_verify: {time.time() - t0:.0f} s; "
          + ("FAILED" if failed else "every result correctly rounded, identical on every target"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
