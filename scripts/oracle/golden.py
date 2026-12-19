"""Golden TSV, format 1: the token codec and the file writer, and Rust's `{}` text for floats.

The format is the one every AGNOS port's harness reads (jivanu's scripts/oracle/golden.py, adapted). One row per call:

    fn <TAB> class <TAB> inputs <TAB> outputs <TAB> note

`inputs` and `outputs` are space-separated typed tokens (`-` when empty); `note` is for review only.

    f:<16 hex>   a binary64's bits           i:<decimal>  an integer (booleans 0 / 1)
    g:<8 hex>    a binary32's bits           s:<pct>      percent-encoded bytes
    e:<E>.<V>    an enum variant by name     E:<Variant>  an error, by its TaraError variant
    n:           None                        v:<len>      a sequence; its elements' tokens follow

Each row's outputs are the accurate value (ADR 001), never an implementation's printed bits. Classes: port plan §6.1.
"""
import math
from fractions import Fraction

import mpfr_ref as M

CLASSES = ("A", "B", "C", "D", "T", "F")


# ── shortest round-trip digits, by exact search ─────────────────────────────────────────────────────────────────────

def shortest_digits(x, single=False, even=False):
    """(digits, k) with |x| = 0.d1d2… × 10^k: the fewest decimal digits that read back as x, the nearest such value, and
    on a tie the larger one, which is core::fmt's rule (flt2dec's shortest mode), or with `even` the one ending in an even
    digit, which is zmij's, serde_json's formatter. x is finite and non-zero; `single` means a binary32 value. The search is exact rational arithmetic, so it shares nothing with a printer it checks."""
    x = abs(x)
    b = M.f32_bits(x) if single else M.bits(x)
    of = M.from_bits32 if single else M.from_bits
    low = 23 if single else 52
    v = Fraction(x)
    up = Fraction(of(b + 1)) - v if math.isfinite(of(b + 1)) else v - Fraction(of(b - 1))
    down = v - Fraction(of(b - 1))
    # flt2dec takes the narrow lower gap at every power of two, the smallest normal included (its gap is really `up`).
    if b >> low and not b & ((1 << low) - 1):
        down = up / 2
    lo, hi, closed = v - down / 2, v + up / 2, b % 2 == 0
    inside = (lambda q: lo <= q <= hi) if closed else (lambda q: lo < q < hi)
    k = math.floor(math.log10(x)) + 1 if x >= 1e-300 else -330
    while Fraction(10) ** k <= v:
        k += 1
    while Fraction(10) ** (k - 1) > v:
        k -= 1
    for n in range(1, 25):
        unit = Fraction(10) ** (k - n)
        q = v // unit
        best = [c for c in (q, q + 1) if c > 0 and inside(c * unit)]
        if best:
            c = min(best, key=lambda c: (abs(c * unit - v), c % 2 if even else -c))
            text = str(c)
            return text.rstrip("0"), k + len(text) - n
    raise AssertionError(f"no short form of {x!r}")


def rust_display(x, single=False):
    """Rust's `{}` of an f64 (or a binary32 with `single`): positional, never an exponent; NaN, inf, -inf."""
    if x != x:
        return "NaN"
    sign = "-" if math.copysign(1.0, x) < 0 else ""
    if math.isinf(x):
        return sign + "inf"
    if x == 0:
        return sign + "0"
    d, k = shortest_digits(x, single)
    if k <= 0:
        return f"{sign}0.{'0' * -k}{d}"
    return sign + (d + "0" * (k - len(d)) if k >= len(d) else f"{d[:k]}.{d[k:]}")


def serde_text(x, single=False):
    """serde_json's text of an f64 field (or an f32 one with `single`): `null` unless finite; positional, always with a
    fraction, for decimal exponents -5 to 15 (f32: -6 to 12); otherwise `1.5e-7`, `1.5e+16`. Checked against serde_json's
    own recorded output by scripts/probes/p3_json.py."""
    if x != x or math.isinf(x):
        return "null"
    sign = "-" if math.copysign(1.0, x) < 0 else ""
    if x == 0:
        return sign + "0.0"
    d, k = shortest_digits(x, single, even=True)
    if not (-6 if single else -5) <= k - 1 <= (12 if single else 15):
        return f"{sign}{d[0]}{'.' + d[1:] if len(d) > 1 else ''}e{k - 1:+d}"
    if k <= 0:
        return f"{sign}0.{'0' * -k}{d}"
    return f"{sign}{d}{'0' * (k - len(d))}.0" if k >= len(d) else f"{sign}{d[:k]}.{d[k:]}"


# ── tokens and rows ─────────────────────────────────────────────────────────────────────────────────────────────────

def f(x): return f"f:{M.bits(float(x)):016x}"
def g(x): return f"g:{M.f32_bits(x):08x}"
def i(x): return f"i:{int(x)}"
def e(enum, variant): return f"e:{enum}.{variant}"
def err(variant): return f"E:{variant}"
def v(n): return f"v:{n}"
def s(text):
    raw = text if isinstance(text, bytes) else text.encode()
    return "s:" + "".join(chr(c) if 0x21 <= c <= 0x7E and c != 0x25 else f"%{c:02X}" for c in raw)


NONE = "n:"


def human(tok):
    kind, body = tok[0], tok[2:]
    if kind == "f":
        return repr(M.from_bits(int(body, 16)))
    if kind == "g":
        return repr(M.from_bits32(int(body, 16))) + "f32"
    return {"n": "None", "v": f"[{body}]"}.get(kind, body)


class Module:
    """The rows of one tests/golden/<name>.tsv, in emission order."""

    def __init__(self, name):
        self.name, self.rows = name, []

    def row(self, fn, cls, ins, outs, extra=""):
        if cls not in CLASSES:
            raise ValueError(f"class {cls}")
        ins, outs = list(ins), list(outs)                                              # an iterator can be read only once
        if not outs:
            raise ValueError(f"{fn}: a row without outputs")
        note = f"{fn}({', '.join(map(human, ins))}) -> {', '.join(map(human, outs))}" + (f" [{extra}]" if extra else "")
        if "\t" in note or "\n" in note:
            raise ValueError(f"{fn}: a tab or newline in the note")
        self.rows.append("\t".join((fn, cls, " ".join(ins) or "-", " ".join(outs) or "-", note)))

    def render(self):
        return "\n".join([
            f"# tara golden corpus, format 1: {self.name}",
            "# reference: binary64 with correctly rounded primitives (MPFR); functional spec: tara 1.1.0. Generated by",
            "# scripts/oracle/gen.py; never committed. Columns: fn, class, inputs, outputs, note (scripts/oracle/golden.py)",
            f"# rows: {len(self.rows)}", *self.rows]) + "\n"


def self_checks():
    for x, want in ((1e-7, "0.0000001"), (1e300, "1" + "0" * 300), (-0.0, "-0"), (0.0, "0"), (math.nan, "NaN"),
                    (math.inf, "inf"), (-math.inf, "-inf"), (-1.0, "-1"), (5772.0, "5772"), (0.1, "0.1"),
                    (0.1 + 0.2, "0.30000000000000004"), (5e-324, "0." + "0" * 323 + "5"),
                    (2.0 ** 53, "9007199254740992"), (1e21, "1" + "0" * 21), (123456.789, "123456.789"),
                    (1.7976931348623157e308, "17976931348623157" + "0" * 292),
                    (2.2250738585072014e-308, "0." + "0" * 307 + "22250738585072014")):
        assert rust_display(x) == want, (x, rust_display(x))
    assert rust_display(M.f32(0.1), single=True) == "0.1" and rust_display(M.f32(16777216.0), single=True) == "16777216"
    # 2^-44 = 5.6843418860808014…e-14, a power of two: …801 lies below its narrow lower gap (2^-98), …802 inside the upper.
    assert rust_display(2.0 ** -44) == "0.00000000000005684341886080802"
    for x, want in ((1.0, "1.0"), (1e15, "1000000000000000.0"), (1e16, "1e+16"), (1.5e-5, "0.000015"), (1.5e-6, "1.5e-6"),
                    (-0.0, "-0.0"), (math.inf, "null"), (5e-324, "5e-324"), (1.7976931348623157e308, "1.7976931348623157e+308")):
        assert serde_text(x) == want, (x, serde_text(x))
    assert serde_text(M.f32(0.1), single=True) == "0.1" and serde_text(M.f32(1e13), single=True) == "1e+13"
    for x in (0.1, 1 / 3, 5e-324, 1.5e300, 2.0 ** -1022, 2.0 ** 60, 9.5e-7):      # every form reads back
        assert float(rust_display(x)) == x and M.from_decimal(rust_display(x)) == x, x
