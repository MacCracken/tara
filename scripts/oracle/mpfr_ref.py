"""Correctly rounded results from the system MPFR library: tara's accuracy reference (ADR 001, ADR 003).

    python3 -I -B scripts/oracle/mpfr_ref.py               # the self-checks
    python3 -I -B scripts/oracle/mpfr_ref.py --check .     # every modelled class-C golden row against MPFR

MPFR (libmpfr.so.6, 4.x) is called through ctypes, so no Python package is needed. It runs at 53 bits with binary64's
exponent range (emin = -1073, emax = 1024) and `mpfr_subnormalize`, so subnormal results, overflow and exact ties round
once, exactly as IEEE round-to-nearest-even does. The binding is bhava 3.1.3's scripts/oracle/mpfr_ref.py (kimiya's
before it), cut to what tara calls. No Rust anywhere.

Interface (binary64 in, binary64 out):
- `exp`, `expm1`, `log`, `log10`, `pow`: the five transcendentals 1.1.0 calls;
- `powi(x, n)`: x^n for an integer n, correctly rounded (D10);
- `from_decimal(text)` / `from_decimal32(text)`: a decimal text's nearest binary64 / binary32, as rustc rounds a float
  literal (subnormals rounded once, overflow to infinity);
- `f32(x)`: Rust's `x as f32`, the nearest binary32, ties to even, as a Python float;
- `bits`, `from_bits`, `f32_bits`, `from_bits32`, `same` (bit-identical, or both NaN), `VERSION`.
"""
import ctypes
import ctypes.util
import math
import pathlib
import re
import struct
import sys
from decimal import Decimal, localcontext
from fractions import Fraction

_m = ctypes.CDLL(ctypes.util.find_library("mpfr") or "libmpfr.so.6")

# mpfr_t on LP64: _mpfr_prec (long), _mpfr_sign (int, padded), _mpfr_exp (long), _mpfr_d (limb *).
_T = ctypes.c_byte * 32
_P = ctypes.c_void_p
_RNDN = 0

_m.mpfr_get_version.restype = ctypes.c_char_p
_m.mpfr_set_emin.argtypes = [ctypes.c_long]
_m.mpfr_set_emax.argtypes = [ctypes.c_long]
_m.mpfr_init2.argtypes = [_P, ctypes.c_long]
_m.mpfr_set_prec.argtypes = [_P, ctypes.c_long]
_m.mpfr_set_d.argtypes = [_P, ctypes.c_double, ctypes.c_int]
_m.mpfr_get_d.argtypes = [_P, ctypes.c_int]
_m.mpfr_get_d.restype = ctypes.c_double
_m.mpfr_subnormalize.argtypes = [_P, ctypes.c_int, ctypes.c_int]
_m.mpfr_subnormalize.restype = ctypes.c_int
# mpfr_strtofr returns the ternary value mpfr_subnormalize needs to round a subnormal text once.
_m.mpfr_strtofr.argtypes = [_P, ctypes.c_char_p, _P, ctypes.c_int, ctypes.c_int]
_m.mpfr_strtofr.restype = ctypes.c_int
for _n in ("exp", "expm1", "log", "log10"):
    getattr(_m, "mpfr_" + _n).argtypes = [_P, _P, ctypes.c_int]
    getattr(_m, "mpfr_" + _n).restype = ctypes.c_int
_m.mpfr_pow.argtypes = [_P, _P, _P, ctypes.c_int]
_m.mpfr_pow.restype = ctypes.c_int

_a, _b, _r, _d = _T(), _T(), _T(), _T()
for _v in (_a, _b, _r, _d):
    _m.mpfr_init2(ctypes.byref(_v), 53)

# (precision, emin, emax) of each format.
F64 = (53, -1073, 1024)
F32 = (24, -148, 128)
_m.mpfr_set_emin(F64[1])
_m.mpfr_set_emax(F64[2])

VERSION = _m.mpfr_get_version().decode()


def bits(x):
    return struct.unpack("<Q", struct.pack("<d", x))[0]


def from_bits(b):
    return struct.unpack("<d", struct.pack("<Q", b))[0]


def same(x, y):
    """Bit-identical, or both NaN (a NaN's payload is not a rounding)."""
    return (x != x and y != y) or bits(x) == bits(y)


def f32(x):
    """Rust's `x as f32`, held as a Python float: the nearest binary32, ties to even, overflow to infinity."""
    if x != x:
        return x
    try:
        return struct.unpack("<f", struct.pack("<f", x))[0]
    except OverflowError:
        return math.copysign(math.inf, x)


def f32_bits(x):
    """The binary32 bits of a binary32 value held as a float."""
    if x == x and f32(x) != x:
        raise ValueError(f"{x!r} is not a binary32 value")
    return struct.unpack("<I", struct.pack("<f", x))[0]


def from_bits32(b):
    return struct.unpack("<f", struct.pack("<I", b))[0]


def _call(name, *args):
    _m.mpfr_set_d(ctypes.byref(_a), args[0], _RNDN)
    if len(args) == 2:
        _m.mpfr_set_d(ctypes.byref(_b), args[1], _RNDN)
        t = _m.mpfr_pow(ctypes.byref(_r), ctypes.byref(_a), ctypes.byref(_b), _RNDN)
    else:
        t = getattr(_m, "mpfr_" + name)(ctypes.byref(_r), ctypes.byref(_a), _RNDN)
    _m.mpfr_subnormalize(ctypes.byref(_r), t, _RNDN)
    return _m.mpfr_get_d(ctypes.byref(_r), _RNDN)


def exp(x): return _call("exp", x)
def expm1(x): return _call("expm1", x)
def log(x): return _call("log", x)
def log10(x): return _call("log10", x)
def pow(x, y): return _call("pow", x, y)


def powi(x, n):
    """Rust's `x.powi(n)` at the accuracy standard (D10): x^n rounded once, for an i32 n."""
    if not isinstance(n, int) or not -(2 ** 31) <= n < 2 ** 31:
        raise ValueError(f"powi: {n!r} is not an i32")
    return _call("pow", x, float(n))


_DECIMAL = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?")


def _decimal(text, fmt):
    if not _DECIMAL.fullmatch(text):
        raise ValueError(f"from_decimal: {text!r} is not a decimal text")
    prec, emin, emax = fmt
    _m.mpfr_set_emin(emin)
    _m.mpfr_set_emax(emax)
    _m.mpfr_set_prec(ctypes.byref(_d), prec)
    t = _m.mpfr_strtofr(ctypes.byref(_d), text.encode(), None, 10, _RNDN)
    _m.mpfr_subnormalize(ctypes.byref(_d), t, _RNDN)
    v = _m.mpfr_get_d(ctypes.byref(_d), _RNDN)
    _m.mpfr_set_emin(F64[1])
    _m.mpfr_set_emax(F64[2])
    return v


def from_decimal(text): return _decimal(text, F64)
def from_decimal32(text): return _decimal(text, F32)


# ── an independent reference for the self-checks: exact rationals and Decimal at 90 digits ──────────────────────────

def round_exact(q, fmt=F64):
    """The nearest value of a format to the exact rational q, ties to even, subnormals and overflow included."""
    prec, emin, emax = fmt
    if q == 0:
        return 0.0
    a = abs(q)
    e = a.numerator.bit_length() - a.denominator.bit_length()
    while Fraction(2) ** e > a:
        e -= 1
    while Fraction(2) ** (e + 1) <= a:
        e += 1
    unit = Fraction(2) ** (max(e + 1, emin + prec - 1) - prec)
    n, rem = divmod(a, unit)
    if rem * 2 > unit or (rem * 2 == unit and n % 2 == 1):
        n += 1
    v = n * unit
    v = math.inf if v >= Fraction(2) ** emax else float(v)
    return -v if q < 0 else v


def _dec_ref(fn, args, digits=90):
    """fn at `digits` significant digits in Decimal, rounded exactly; refuses a value too close to a boundary."""
    with localcontext() as ctx:
        ctx.prec = digits + 330 if fn == "expm1" else digits
        ctx.Emax, ctx.Emin = 999999, -999999
        xs = [Decimal(a) for a in args]
        d = {"exp": lambda: xs[0].exp(), "expm1": lambda: xs[0].exp() - 1, "log": lambda: xs[0].ln(),
             "log10": lambda: xs[0].log10(), "pow": lambda: (xs[1] * xs[0].ln()).exp()}[fn]()
    q = Fraction(d)
    slack = abs(q) * Fraction(1, 10 ** (digits - 10))
    lo, hi = round_exact(q - slack), round_exact(q + slack)
    if lo != hi:
        raise AssertionError(f"_dec_ref: {fn}{args} lies too close to a rounding boundary")
    return lo


# The exponents 1.1.0 passes to powi (rustsrc.powi_exponents, checked against the record by cr_verify.py).
POWI_N = (-3, 2, 3, 4, 5, 6, 7, 8, 10, 11, 19, 40)


def self_checks():
    # Exact ties round to even (glibc 2.44's pow returns 121 here: kimiya port-parity.md §8).
    assert bits(pow(3 * 2.0 ** -215, 5.0)) == 122 and bits(powi(3 * 2.0 ** -215, 5)) == 122
    assert pow(0.5, 1075.0) == 0.0 and bits(pow(0.5, 1074.0)) == 1
    # Subnormal, overflow and −1 ends.
    assert bits(exp(-745.1332191019411)) == 1 and exp(-745.2) == 0.0
    assert exp(709.78) < math.inf and exp(709.8) == math.inf
    assert expm1(-40.0) == -1.0 and expm1(1e-300) == 1e-300 and expm1(5e-324) == 5e-324
    # Specials (C99 Annex F, as glibc's).
    for fn, x, want in ((log, 1.0, 0.0), (log, 0.0, -math.inf), (log, -0.0, -math.inf), (log, math.inf, math.inf),
                        (log, -1.0, math.nan), (log10, 1.0, 0.0), (log10, 0.0, -math.inf), (log10, -2.0, math.nan),
                        (exp, -math.inf, 0.0), (exp, math.inf, math.inf), (exp, -0.0, 1.0), (exp, math.nan, math.nan),
                        (expm1, -0.0, -0.0), (expm1, 0.0, 0.0), (expm1, -math.inf, -1.0), (expm1, math.nan, math.nan)):
        assert same(fn(x), want), (fn.__name__, x)
    for x, y, want in ((-1.0, math.inf, 1.0), (math.nan, 0.0, 1.0), (1.0, math.nan, 1.0), (-0.0, 3.0, -0.0),
                       (-0.0, -1.0, -math.inf), (-1.0, 0.5, math.nan), (0.0, 2.0, 0.0), (math.inf, -1.0, 0.0)):
        assert same(pow(x, y), want), (x, y)
    # log10(10^k) and pow(10, k) are exact where 10^k is; pow(x, 0.5) is sqrt(x).
    for k in range(23):
        assert log10(10.0 ** k) == float(k) and pow(10.0, float(k)) == float(10 ** k), k
    for x in (3.0, 10.0, 1e-300, 5e-324, 1.7976931348623157e308):
        assert pow(x, 0.5) == math.sqrt(x), x
    # powi against the exact rational power, rounded once; n = 2 is x·x (D10).
    for x in (0.3, 1.1, 5772.0, 1e-30, 7.5e40, -2.7, 0.02, 1.0 + 2.0 ** -52, 2.0 ** -300 / 3.0):
        for n in POWI_N:
            assert same(powi(x, n), round_exact(Fraction(x) ** n)), (x, n)
        assert same(powi(x, 2), x * x), x
    # The transcendentals against Decimal at 90 digits, over tara's kinds of argument.
    for x in (0.1, 0.7, 1.5, 3.7, 12.0, 5772.0, 1.0 + 2.0 ** -50, 5e-324, 1.7e308):
        for fn in ("log", "log10"):
            assert globals()[fn](x) == _dec_ref(fn, (x,)), (fn, x)
        assert pow(x, 0.25) == _dec_ref("pow", (x, 0.25)), x
    for x in (1e-10, -1e-10, 0.3, -0.3, 24.9, -36.0, 700.0):
        for fn in ("exp", "expm1"):
            assert globals()[fn](x) == _dec_ref(fn, (x,)), (fn, x)
    # A decimal text rounds once: just above and below the midpoint 5·2^-1075.
    assert from_decimal("1.2351641146031164e-323") == 3 * 5e-324
    assert from_decimal("1.2351641146031163e-323") == 2 * 5e-324
    assert from_decimal("1.8e308") == math.inf and bits(from_decimal("-0.0")) == 1 << 63
    assert f32_bits(from_decimal32("0.1")) == 0x3DCCCCCD and from_decimal32("3.4028235677973367e38") == math.inf
    for bad in ("1_000.0", "1.0f64", "", "0x10", "1e"):
        try:
            from_decimal(bad)
        except ValueError:
            continue
        raise AssertionError(f"from_decimal accepted {bad!r}")
    # `as f32`: ties to even, overflow, a subnormal result.
    assert f32_bits(f32(1.0 + 2.0 ** -24)) == 0x3F800000 and f32_bits(f32(1.0 + 3 * 2.0 ** -24)) == 0x3F800002
    assert f32(1e39) == math.inf and f32(-1e39) == -math.inf and f32_bits(f32(2.0 ** -149)) == 1


# ── the golden corpus's class-C rows ────────────────────────────────────────────────────────────────────────────────

# Golden function name → its model: one call of one primitive.
CR_FN = {"f64::exp": exp, "f64::exp_m1": expm1, "f64::ln": log, "f64::log10": log10, "f64::powf": pow, "f64::powi": powi}


def check(root):
    """Every class-C row of a single primitive, recomputed here. Rows of other functions are counted, not judged: their
    models are gen.py's. Returns the number of failures."""
    golden = pathlib.Path(root) / "tests" / "golden"
    if not golden.is_dir():
        raise SystemExit(f"mpfr_ref: no {golden} (write it first: scripts/oracle/gen.py --write .)")
    rows = bad = other = 0
    for path in sorted(golden.glob("*.tsv")):
        for n, line in enumerate(path.read_text(encoding="utf-8").split("\n"), 1):
            if not line or line.startswith("#"):
                continue
            fn, cls, ins, outs, _ = line.split("\t", 4)
            if cls != "C":
                continue
            if fn not in CR_FN:
                other += 1
                continue
            rows += 1
            args = [int(t[2:]) if t[0] == "i" else from_bits(int(t[2:], 16)) for t in ins.split(" ")]
            if not same(CR_FN[fn](*args), from_bits(int(outs[2:], 16))):
                bad += 1
                print(f"FAILED {path.name}:{n}: {fn}{tuple(args)}")
    print(f"mpfr_ref --check: {rows} single-primitive class C rows, {bad} failed; {other} others (MPFR {VERSION})")
    return bad


def main(argv):
    self_checks()
    if argv[1:2] == ["--check"]:
        return 1 if check(argv[2] if len(argv) > 2 else ".") else 0
    if argv[1:]:
        print(__doc__.split("\n\n")[1], file=sys.stderr)
        return 2
    print(f"mpfr_ref: self-checks pass (MPFR {VERSION})")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
