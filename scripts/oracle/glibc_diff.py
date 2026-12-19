"""How far 1.1.0's values are from the accurate ones, function by function (class F (1), port plan §6.1). Measured, not gated.

    python3 -I -B scripts/oracle/glibc_diff.py

Each golden row of the closed-form physics is recomputed on the primitives 1.1.0 ran on, this host's glibc and
compiler-builtins' powi (model/num.py's "libm"), and compared with its correctly rounded value. An enum, an integer or a text
that differs is a star 1.1.0 classifies otherwise: such rows are counted, with one of them.
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import mpfr_ref as M  # noqa: E402
from emit import physics, soorat  # noqa: E402
from model import giant, hrdiag, num, track  # noqa: E402


def ulps(a, b):
    """The distance between two finite doubles in units of the last place; 0 for the same value or two NaNs."""
    if a == b or (a != a and b != b):
        return 0
    if not (math.isfinite(a) and math.isfinite(b)):
        return math.inf
    key = lambda x: M.bits(x) if x >= 0 else -M.bits(-x)
    return abs(key(a) - key(b))


def flat(v):
    """The values of a result, in order: a record's cells, an evaluator's state, several values, one, or None."""
    if isinstance(v, (giant.GbCoeffs, track.Track)):
        return physics.sse_giant.cells(v)
    if isinstance(v, hrdiag.HrState):
        return [v.kw, v.mt, v.mc, v.lum, v.r]
    return list(v) if isinstance(v, tuple) else [v]


def numbers(v):
    """The floats of a nested list, in order."""
    return [v] if isinstance(v, float) else [x for part in v for x in numbers(part)] if isinstance(v, list) else []


def main():
    print("| Function | Rows | differ | largest, ulp |\n|---|---:|---:|---:|")
    for file, name, _, _, fn, args in physics.calls():
        num.use(num.CR)
        want = [flat(fn(*a)) for a in args]
        num.use(num.libm())
        got = [flat(fn(*a)) for a in args]
        num.use(num.CR)
        kinds = lambda v: [x for x in v if not isinstance(x, float)]
        other = [k for k, (w, g) in enumerate(zip(want, got)) if kinds(w) != kinds(g)]
        d = [max((ulps(x, y) for x, y in zip(w, g) if isinstance(x, float)), default=0)
             for w, g in zip(want, got) if kinds(w) == kinds(g)]
        if any(d):
            print(f"| `{name}` | {len(args)} | {sum(x > 0 for x in d)} | {max(d)} |")
        if other:
            k = other[0]
            print(f"| `{name}`: another type | {len(args)} | {len(other)} | {args[k]}: {kinds(want[k])} here, {kinds(got[k])} in 1.1.0 |")
    tally = {}
    for name, _, _, fn, args, _ in soorat.calls():
        num.use(num.CR)
        want = numbers(fn(*args))
        num.use(num.libm())
        got = numbers(fn(*args))
        d = max(map(ulps, want, got), default=0)
        n, differ, most = tally.get(name, (0, 0, 0))
        tally[name] = n + 1, differ + (d > 0), max(most, d)
    num.use(num.CR)
    for name, (n, differ, most) in tally.items():
        if differ:
            print(f"| `{name.split('::', 1)[1]}` | {n} | {differ} | {most} |")
    return 0


if __name__ == "__main__":
    sys.exit(main())
