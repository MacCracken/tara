"""The model's primitives, under their Rust names: what `x.powf(y)`, `x.max(y)` and the rest mean at the accuracy standard.

Three backends, chosen per process with `use`:
- "cr" (the default, the reference): every transcendental correctly rounded by MPFR, `powi` as x^n rounded once (D10);
- "libm": 1.1.0 as it ran on x86_64 Linux: glibc's functions through ctypes, and compiler-builtins' square-and-multiply
  for `powi`. Measured, never gated (class F, P4);
- a wrapper set by `count` or `log`, for P5's call counts and P2's arguments.

`max_`, `min_` and `clamp` follow Rust: a NaN operand of max / min is ignored; equal operands (±0 included) give the second,
as the port's stdlib helpers do (P1). A float division by zero raises in Python, and is left to raise: `div` is for the
sites where Rust's infinity or NaN is reachable.
"""
import ctypes
import math

import mpfr_ref as M

_CACHE_MAX = 1 << 17


def _cached(fn):
    """fn memoized on its arguments. A zero argument is not cached: 0.0 and -0.0 are one dictionary key."""
    memo = {}

    def call(*args):
        got = memo.get(args)
        if got is None:
            got = fn(*args)
            if 0.0 not in args:
                if len(memo) >= _CACHE_MAX:
                    memo.clear()
                memo[args] = got
        return got
    return call


def powidf2(x, n):
    """compiler-builtins' `__powidf2`, which is also LLVM's expansion of a constant exponent: square and multiply."""
    a, k, r = x, abs(n), 1.0
    while True:
        if k & 1:
            r *= a
        k >>= 1
        if not k:
            return div(1.0, r) if n < 0 else r
        a *= a


def _libm(name, arity):
    fn = getattr(ctypes.CDLL("libm.so.6"), name)
    fn.argtypes, fn.restype = [ctypes.c_double] * arity, ctypes.c_double
    return fn


NAMES = ("exp", "expm1", "ln", "log10", "powf", "powi")
CR = {"exp": M.exp, "expm1": M.expm1, "ln": M.log, "log10": M.log10, "powf": M.pow, "powi": M.powi}


def libm():
    return {"exp": _libm("exp", 1), "expm1": _libm("expm1", 1), "ln": _libm("log", 1), "log10": _libm("log10", 1),
            "powf": _libm("pow", 2), "powi": powidf2}


_fn = {}


def use(table, cached=True):
    """Make `table` (one function for each of NAMES) the backend."""
    for n in NAMES:
        _fn[n] = _cached(table[n]) if cached else table[n]


def count(table, counts):
    """The backend `table`, counting each call in `counts` (a dict by name)."""
    def wrap(n):
        f = table[n]

        def call(*args):
            counts[n] = counts.get(n, 0) + 1
            return f(*args)
        return call
    use({n: wrap(n) for n in NAMES}, cached=False)


def log(table, seen):
    """The backend `table`, adding each call's arguments to the set `seen[name]`."""
    def wrap(n):
        f, s = table[n], seen.setdefault(n, set())

        def call(*args):
            s.add(args)
            return f(*args)
        return call
    use({n: wrap(n) for n in NAMES}, cached=False)


use(CR)


def exp(x): return _fn["exp"](x)
def exp_m1(x): return _fn["expm1"](x)
def ln(x): return _fn["ln"](x)
def log10(x): return _fn["log10"](x)
def powf(x, y): return _fn["powf"](x, y)
def powi(x, n): return x * x if n == 2 else _fn["powi"](x, n)


def sqrt(x):
    return math.sqrt(x) if x >= 0 or x != x else math.nan


def abs_(x):
    return math.fabs(x)


def max_(a, b):
    return b if a != a else a if b != b or a > b else b


def min_(a, b):
    return b if a != a else a if b != b or a < b else b


def clamp(x, lo, hi):
    return lo if x < lo else hi if x > hi else x


def div(a, b):
    """IEEE a / b where b may be a zero."""
    if b != 0 or b != b:
        return a / b
    if a == 0 or a != a:
        return math.nan
    return math.copysign(math.inf, a) * math.copysign(1.0, b)
