"""The golden module `error`: TaraError's Display text, and the message of a rejected value (star.rs's `invalid`), whose
number is Rust's `{}` text of an f64 (D7). Class A, bytes."""
import random

import golden as G
import mpfr_ref as M
import rustsrc as R

TEXTS = ["", "bad mass", "overflow", "no lines", "diverged", "file not found", "तारा ★", "tab\tand newline\n", "a" * 200]
VALUES = [-1.0, 0.0, -0.0, float("nan"), float("inf"), float("-inf"), 1e-7, 1e300, -5e-324, 5e-324, 1.7976931348623157e308,
          -1.7976931348623157e308, 2.2250738585072014e-308, 0.1 + 0.2, 1e21, 1e16, 5772.5, -273.15]


def emit():
    m = G.Module("error")
    variants = next(e for e in R.enums("error.rs") if e[0] == "TaraError")[4]
    for name, payload, attrs in variants:
        shape = next(a for a in attrs if a.startswith("error("))[7:-2]            # error("invalid parameter: {0}")
        if payload != "(String)" or not shape.endswith("{0}") or shape.count("{") != 1:
            raise ValueError(f"TaraError::{name}: a Display this emitter does not model: {shape}")
        for t in TEXTS:
            m.row("TaraError::to_string", "A", [G.e("TaraError", name), G.s(t)], [G.s(shape[:-3] + t)])
    rng = random.Random(4102)
    values = VALUES + [M.from_bits(rng.getrandbits(64)) for _ in range(60)]
    for name, requirement in (("mass_solar", "finite and positive"), ("age_years", "finite and non-negative"),
                              ("metallicity", "finite")):
        for x in values:
            text = f"{name} must be {requirement}, got {G.rust_display(x)}"
            m.row("star::invalid", "A", [G.s(name), G.s(requirement), G.f(x)], [G.err("InvalidParameter"), G.s(text)])
    return m
