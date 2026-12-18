"""serde_json's text of 1.1.0's 26 serde types, from their recorded Rust declarations (D6, ADR 004).

A value is built from Python data by Rust type text: an f64 or f32 as a float, u8 as an int, String and a unit enum as a
str, Option as None or the value, Vec and arrays as lists, a struct as a list of its fields in order, and TaraError as
(variant, text). `text` gives the document and its tape: one letter a leaf in document order, which says how the port's
codec must print it back (f: f64, g: f32, i: integer, s: string, n: null).
"""
import re

import golden as G
import rustsrc as R

STRUCTS = {s[0]: [(f[0], f[2]) for f in s[4]] for f in R.FILES for s in R.structs(f) if "Serialize" in s[2]}
ENUMS = {e[0]: [(v[0], v[1]) for v in e[4]] for f in R.FILES for e in R.enums(f) if "Serialize" in e[2]}
TYPES = [*STRUCTS, *ENUMS]

_ESCAPES = {'"': '\\"', "\\": "\\\\", "\b": "\\b", "\f": "\\f", "\n": "\\n", "\r": "\\r", "\t": "\\t"}


def string(s):
    """serde_json's string: the two-letter escapes, `\\u00xx` for other controls, everything else as it is."""
    return '"' + "".join(_ESCAPES.get(c) or (f"\\u{ord(c):04x}" if c < " " else c) for c in s) + '"'


def text(ty, v):
    """(document, tape) of value `v` of Rust type `ty`."""
    if ty in ("f64", "f32"):
        t = G.serde_text(v, single=ty == "f32")
        return t, "n" if t == "null" else "f" if ty == "f64" else "g"
    if ty == "u8":
        return str(v), "i"
    if ty == "String":
        return string(v), "s"
    if ty in STRUCTS:
        parts = [(name, text(t, x)) for (name, t), x in zip(STRUCTS[ty], v, strict=True)]
        return "{" + ",".join(f'"{n}":{d}' for n, (d, _) in parts) + "}", "".join(t for _, (_, t) in parts)
    if ty in ENUMS:
        if isinstance(v, tuple):
            return f'{{"{v[0]}":{string(v[1])}}}', "s"
        if (v, "") not in ENUMS[ty]:
            raise ValueError(f"{ty} has no unit variant {v}")
        return f'"{v}"', "s"
    m = re.fullmatch(r"Option<(.+)>", ty)
    if m:
        return ("null", "n") if v is None else text(m[1], v)
    m = re.fullmatch(r"Vec<(.+)>", ty) or re.fullmatch(r"\[(.+);(\d+)\]", ty)
    if not m:
        raise ValueError(f"no serde form for {ty}")
    if ty[0] == "[" and len(v) != int(m[2]):
        raise ValueError(f"{ty} with {len(v)} elements")
    parts = [text(m[1], x) for x in v]
    return "[" + ",".join(d for d, _ in parts) + "]", "".join(t for _, t in parts)


def sample(ty, rng, f64, f32):
    """A value of type `ty`: floats from the callables `f64()` and `f32()`, the rest from `rng`."""
    if ty == "f64":
        return f64()
    if ty == "f32":
        return f32()
    if ty == "u8":
        return rng.choice((0, 1, 5, 9, 255))
    if ty == "String":
        return rng.choice(("", "G2V", "Sun", 'quote " and \\ slash', "tab\tnewline\ncontrol\x01\x1f\x7f", "तारा ★ 𝒯", "/"))
    if ty in STRUCTS:
        return [sample(t, rng, f64, f32) for _, t in STRUCTS[ty]]
    if ty in ENUMS:
        name, payload = rng.choice(ENUMS[ty])
        return (name, sample("String", rng, f64, f32)) if payload else name
    if ty.startswith("Option<"):
        return None if rng.random() < 0.4 else sample(ty[7:-1], rng, f64, f32)
    if ty.startswith("Vec<"):
        return [sample(ty[4:-1], rng, f64, f32) for _ in range(rng.choice((0, 1, 2, 5)))]
    el, n = re.fullmatch(r"\[(.+);(\d+)\]", ty).groups()
    return [sample(el, rng, f64, f32) for _ in range(int(n))]
