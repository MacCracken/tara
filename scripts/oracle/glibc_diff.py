"""How far 1.1.0's values are from the accurate ones, function by function (class F (1), port plan §6.1). Measured, not gated.

    python3 -I -B scripts/oracle/glibc_diff.py

Each golden row of the closed-form physics is recomputed on the primitives 1.1.0 ran on, this host's glibc and
compiler-builtins' powi (model/num.py's "libm"), and compared with its correctly rounded value. An enum, an integer or a text
that differs would be a star 1.1.0 classified otherwise, and is listed.
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import mpfr_ref as M  # noqa: E402
from emit import physics  # noqa: E402
from model import num  # noqa: E402


def ulps(a, b):
    """The distance between two finite doubles in units of the last place; 0 for the same value or two NaNs."""
    if a == b or (a != a and b != b):
        return 0
    if not (math.isfinite(a) and math.isfinite(b)):
        return math.inf
    key = lambda x: M.bits(x) if x >= 0 else -M.bits(-x)
    return abs(key(a) - key(b))


def main():
    print("| Function | Rows | differ | largest, ulp |\n|---|---:|---:|---:|")
    for file, name, _, ret, fn, args in physics.calls():
        flat = physics.sse_giant.cells if ret in physics.sse_giant.CELLS else lambda v: list(v) if isinstance(v, tuple) else [v]
        num.use(num.CR)
        want = [flat(fn(*a)) for a in args]
        num.use(num.libm())
        got = [flat(fn(*a)) for a in args]
        num.use(num.CR)
        if ret == "f64" or ret.startswith("(") or set(physics.RECORDS.get(ret, "-")) == {"f64"} or ret in physics.sse_giant.CELLS:
            d = [max(map(ulps, w, g)) for w, g in zip(want, got)]
            if any(d):
                print(f"| `{name}` | {len(d)} | {sum(x > 0 for x in d)} | {max(d)} |")
        else:
            for a, w, g in zip(args, want, got):
                if w != g:
                    print(f"| `{name}`{a} | | {w} here, {g} in 1.1.0 | |")
    return 0


if __name__ == "__main__":
    sys.exit(main())
