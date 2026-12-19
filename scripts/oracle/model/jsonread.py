"""How 1.1.0 reads JSON: serde_json 1.0.157's `from_str` into the serde types, by their recorded Rust declarations (ADR 004).

Transcribed from serde_json's src/de.rs and src/read.rs and serde_derive 1.0.230's visitors, the versions rust-old/Cargo.lock
pins. Values are jsontext.py's: `text(ty, read(ty, doc)[0])` is the document 1.1.0 would write back. The one difference is
meant (ADR 001): a float is the correctly rounded value of its text, where serde_json, built without `float_roundtrip`, can be
off in the last place.
"""
import math
import re
from fractions import Fraction

import mpfr_ref as M
import rustsrc as R
from model import jsontext as J



def _default(file, ty, attr):
    """The value of a field whose attribute is `serde(default)` or `serde(default="fn")`, the fn giving one literal."""
    m = re.fullmatch(r'serde\(default(?:="(\w+)")?\)', attr)
    if not m:
        raise ValueError(f"{attr} is not modelled")
    if m[1]:
        (literal,) = R.float_literals(file)[m[1]]
        return M.from_decimal(literal)
    if ty == "f64":
        return 0.0
    (variant,) = [v[0] for f in R.FILES for e in R.enums(f) if e[0] == ty for v in e[4] if "default" in v[2]]
    return variant


DEFAULTS = {(s[0], f[0]): _default(file, f[2], f[3]) for file in R.FILES for s in R.structs(file) if s[0] in J.STRUCTS
            for f in s[4] if f[3]}
DEPTH = 128             # the open containers the port's parser allows (bayan's limit)
ESCAPES = {'"': '"', "\\": "\\", "/": "/", "b": "\b", "f": "\f", "n": "\n", "r": "\r", "t": "\t"}


class Refused(Exception):
    """serde_json returns an error."""


class Reader:
    """`mapped` collects what serde_json passes over, in a member it ignores, and the port refuses (ADR 004)."""

    def __init__(self, doc):
        self.s, self.i, self.depth, self.mapped = doc, 0, 0, set()

    def peek(self):
        return self.s[self.i] if self.i < len(self.s) else ""

    def next(self):
        c = self.peek()
        self.i += 1
        return c

    def blank(self):
        """parse_whitespace: skips blanks and peeks."""
        while self.peek() and self.peek() in " \n\t\r":
            self.i += 1
        return self.peek()

    def expect(self, c):
        if self.next() != c:
            raise Refused(f"expected {c!r} at {self.i - 1}")

    def word(self, w):
        for c in w:
            self.expect(c)

    # ── scalars ─────────────────────────────────────────────────────────────────────────────────────────────────────

    def number(self):
        """(kind, value, text): parse_integer and what follows it; kind is U64, I64 or F64."""
        start = self.i
        if self.peek() == "-":
            self.i += 1
        m = re.compile(r"(?:0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]+)?", re.ASCII).match(self.s, self.i)
        if not m or (m[0] == "0" and self.s[m.end():m.end() + 1].isascii() and self.s[m.end():m.end() + 1].isdigit()):
            raise Refused(f"invalid number at {start}")
        self.i = m.end()
        if self.peek() in (".", "e", "E") and not m[2]:
            raise Refused(f"invalid number at {start}")
        t = self.s[start:self.i]
        if not m[1] and not m[2]:
            n = int(t)
            if t[0] != "-" and n < 2 ** 64:
                return "U64", n, t
            if t[0] == "-" and -2 ** 63 <= n < 0:
                return "I64", n, t
        return "F64", None, t

    def f64(self):
        if self.blank() not in tuple("-0123456789"):
            raise Refused("not a number")
        kind, n, t = self.number()
        x = M.from_decimal(t)
        if math.isinf(x):
            raise Refused("number out of range")
        return x

    def f32(self):
        """serde's f32: a number with a point or an exponent by way of its f64, and an integer at once (visit_u64, visit_i64)."""
        if self.blank() not in tuple("-0123456789"):
            raise Refused("not a number")
        kind, n, t = self.number()
        if kind != "F64":
            return M.round_exact(Fraction(n), M.F32)
        x = M.from_decimal(t)
        if math.isinf(x):
            raise Refused("number out of range")
        return M.f32(x)

    def u8(self):
        if self.blank() not in tuple("-0123456789"):
            raise Refused("not a number")
        kind, n, _ = self.number()
        if kind == "F64" or not 0 <= n <= 255:
            raise Refused("not a u8")
        return n

    def hex4(self):
        h = self.s[self.i:self.i + 4]
        if not re.fullmatch(r"[0-9a-fA-F]{4}", h, re.ASCII):
            raise Refused("invalid escape")
        self.i += 4
        return int(h, 16)

    def string(self, read=True):
        """parse_str, or with `read` off ignore_str, which takes any four hex digits."""
        self.expect('"')
        out = []
        while True:
            c = self.next()
            if c == '"':
                return "".join(out)
            if c == "" or c < " ":
                raise Refused("end of text or a control character in a string")
            if c != "\\":
                out.append(c)
                continue
            c = self.next()
            if c != "u":
                if c not in ESCAPES:
                    raise Refused("invalid escape")
                out.append(ESCAPES[c])
                continue
            n = self.hex4()
            if 0xD800 <= n <= 0xDBFF and self.s[self.i:self.i + 2] == "\\u":
                back = self.i
                self.i += 2
                low = self.hex4()
                if 0xDC00 <= low <= 0xDFFF:
                    out.append(chr(0x10000 + (n - 0xD800 << 10) + low - 0xDC00))
                    continue
                self.i = back
            if 0xD800 <= n <= 0xDFFF:
                if read:
                    raise Refused("lone surrogate")
                self.mapped.add("a lone surrogate escape")
                continue
            out.append(chr(n))

    def ignore(self):
        """ignore_value: any JSON value, its strings unread and its nesting unlimited."""
        c = self.blank()
        if c == '"':
            self.string(read=False)
        elif c in ("n", "t", "f"):
            self.word({"n": "null", "t": "true", "f": "false"}[c])
        elif c and c in "-0123456789":
            self.number()
        elif c in ("[", "{"):
            self.open(c)
            first = True
            while self.more("]" if c == "[" else "}", first):
                first = False
                if c == "{":
                    if self.blank() != '"':
                        raise Refused("a key must be a string")
                    self.string(read=False)
                    self.colon()
                self.ignore()
            self.depth -= 1
        else:
            raise Refused("expected a value")

    # ── containers ──────────────────────────────────────────────────────────────────────────────────────────────────

    def open(self, c):
        self.expect(c)
        self.depth += 1
        if self.depth > DEPTH:
            self.mapped.add(f"nesting past {DEPTH} levels")

    def colon(self):
        self.blank()
        self.expect(":")

    def more(self, close, first):
        """Whether another element or key follows; consumes the comma, or the closing bracket."""
        c = self.blank()
        if c == close:
            self.i += 1
            return False
        if not first:
            self.expect(",")
            if self.blank() == close:
                raise Refused("trailing comma")
        return True

    def seq(self, ty, count=None):
        if self.blank() != "[":
            raise Refused("not an array")
        self.open("[")
        out = []
        while self.more("]", not out):
            if len(out) == count:
                raise Refused("too many elements")
            out.append(self.read(ty))
        self.depth -= 1
        if count is not None and len(out) != count:
            raise Refused("too few elements")
        return out

    def struct(self, ty):
        """serde_derive's visitor: an object by name, or an array by position."""
        fields = J.STRUCTS[ty]
        c = self.blank()
        if c not in ("{", "["):
            raise Refused("neither an object nor an array")
        self.open(c)
        got, first = {}, True
        while self.more("}" if c == "{" else "]", first):
            first = False
            if c == "[":
                if len(got) == len(fields):
                    raise Refused("too many elements")
                name, t = fields[len(got)]
                got[name] = self.read(t)
                continue
            if self.blank() != '"':
                raise Refused("a key must be a string")
            name = self.string()
            if name in got:
                raise Refused(f"duplicate field {name}")
            self.colon()
            t = dict(fields).get(name)
            if t is None:
                self.ignore()
            else:
                got[name] = self.read(t)
        self.depth -= 1
        for name, t in fields:
            if name in got:
                continue
            if (ty, name) in DEFAULTS:                          # in an object, and in an array that stops short of it
                got[name] = DEFAULTS[ty, name]
            elif c == "{" and t.startswith("Option<"):
                got[name] = None
            else:
                raise Refused(f"missing field {name}")
        return [got[name] for name, _ in fields]

    def enum(self, ty):
        variants = dict(J.ENUMS[ty])
        c = self.blank()
        if c == '"':
            name = self.string()
            if variants.get(name) != "":
                raise Refused("not a unit variant")
            return name
        if c != "{":
            raise Refused("not an enum")
        self.open("{")
        if self.blank() != '"':
            raise Refused("a key must be a string")
        name = self.string()
        if name not in variants:
            raise Refused("unknown variant")
        self.colon()
        if variants[name]:
            value = (name, self.read(variants[name][1:-1]))
        else:
            self.blank()
            self.word("null")
            value = name
        self.blank()
        self.expect("}")
        self.depth -= 1
        return value

    def read(self, ty):
        if ty in ("f64", "f32", "u8"):
            return getattr(self, ty)()
        if ty == "String":
            if self.blank() != '"':
                raise Refused("not a string")
            return self.string()
        if ty in J.STRUCTS:
            return self.struct(ty)
        if ty in J.ENUMS:
            return self.enum(ty)
        if ty.startswith("Option<"):
            if self.blank() == "n":
                self.word("null")
                return None
            return self.read(ty[7:-1])
        if ty.startswith("Vec<"):
            return self.seq(ty[4:-1])
        m = re.fullmatch(r"\[(.+);(\d+)\]", ty)
        if not m:
            raise ValueError(f"no reader for {ty} yet")
        return self.seq(m[1], int(m[2]))


def read(ty, doc):
    """(value, what the port refuses in it): the bytes `doc` as a Rust `ty`. Raises Refused as serde_json returns an error."""
    try:
        r = Reader(doc.decode())
    except UnicodeDecodeError:
        raise Refused("not UTF-8: no &str") from None
    v = r.read(ty)
    if r.blank():
        raise Refused("trailing characters")
    return v, r.mapped


def self_checks():
    for ty, doc, want in (("f64", b" -0 ", "-0.0"), ("f64", b"1E5", "100000.0"), ("u8", b"255", "255"),
                          ("SpectralClass", b'{"G":null}', '"G"'), ("String", rb'"\ud83d\ude00\/"', '"\U0001F600/"'),
                          ("TaraError", b'{"Io":"a"}', '{"Io":"a"}'), ("[f64;2]", b"[1,2]", "[1.0,2.0]"),
                          ("f32", b"9007199791611905", "9.0072e+15"), ("f32", b"9007199791611905.0", "9.007199e+15"),
                          ("f32", b"1e39", "null"), ("f32", b"-0", "-0.0"), ("StarField", b"[[[[1,2,3],4,5,6]]]",
                           '{"stars":[{"position":[1.0,2.0,3.0],"magnitude":4.0,"color_index":5.0,"radius":6.0}]}'),
                          ("StellarState", b'["BlackHole",1,2,3,4]', '{"phase":"BlackHole","luminosity_solar":1.0,"radius_solar":2.0,'
                           '"temperature_k":3.0,"core_mass_fraction":4.0,"stellar_type":"MainSequence","mass_solar":0.0,'
                           '"core_mass_solar":0.0}')):
        v, _ = read(ty, doc)
        assert J.text(ty, v)[0] == want, (ty, doc, v)
    for ty, doc in (("f64", b"01"), ("f64", b"1."), ("f64", b"1e400"), ("f64", b"null"), ("u8", b"-0"), ("u8", b"1.0"),
                    ("u8", b"256"), ("String", b'"\\ud800"'), ("String", b'"a\tb"'), ("SpectralClass", b'{"G":1}'),
                    ("TaraError", b'"Io"'), ("StellarState", b'["BlackHole",1,2,3]'), ("SseOptions", b"{}"), ("SseOptions", b"[]"),
                    ("[f64;2]", b"[1,2,]"), ("[f64;2]", b"[1,2,3]"), ("f64", b"1 2"), ("f64", b"")):
        try:
            got = read(ty, doc)
        except Refused:
            continue
        raise AssertionError((ty, doc, got))
