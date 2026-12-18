"""What level a `TARA_LOG` value gives tara's events (D9, ADR 002 row 8).

`rust_level` transcribes tracing-subscriber 0.3.23's EnvFilter (src/filter/env/directive.rs: `Directive::parse` and its order)
for directives without spans. `level` is the port's: Rust's answer for the lists whose items are level words and `tara`
directives, which is one level for the whole library, and a refusal of every other list.
"""
import re

LEVELS = ("off", "error", "warn", "info", "debug", "trace")          # Rust's numbers, which are sakshi's SK_*
TRACE = 5


def level_word(text):
    """LevelFilter::from_str: a number (usize's parse takes a leading `+`), or a name in any ASCII case; None if neither."""
    if re.fullmatch(r"\+?[0-9]+", text, re.ASCII):
        return int(text) if int(text) <= TRACE else None
    name = "".join(chr(ord(c) + 32) if "A" <= c <= "Z" else c for c in text)
    return LEVELS.index(name) if name in LEVELS else None


def directive(item):
    """(target or None, level) of one item, or None where Rust refuses it. Spans and fields are not modelled."""
    if item != item.strip() or "[" in item:
        raise ValueError(f"not modelled: {item!r}")
    if item[0] not in "-:_" and not item[0].isalnum():
        return None
    target, eq, word = item.partition("=")
    if eq:
        lv = TRACE if word == "" else level_word(word)
        return None if lv is None else (target, lv)
    lv = level_word(item)
    return (item, TRACE) if lv is None else (None, lv)


def rust_level(text, target):
    """The level EnvFilter gives events of `target`: 0 (off) when no directive matches. None: the list is refused."""
    found = {}
    for item in filter(None, text.split(",")):
        d = directive(item)
        if d is None:
            return None
        found[d[0]] = d[1]                                           # an equal directive replaces the earlier one
    best = max((t for t in found if t is not None and target.startswith(t)), key=len, default=None)
    return found.get(best, 0)


def level(text):
    """The port's level for a `TARA_LOG` value, or None: refused, so the default applies."""
    for item in filter(None, text.split(",")):
        target, eq, word = item.partition("=")
        if target == "tara" and (word == "" or level_word(word) is not None):
            continue
        if eq or item[0] == "+" or level_word(item) is None:
            return None
    levels = {rust_level(text, f"tara::{m}") for m in ("star", "sse", "sse::evolv", "spectral")}
    assert len(levels) == 1, (text, levels)
    return levels.pop()


def self_checks():
    for text, want in (("", 0), (",", 0), ("debug", 4), ("DEBUG,info", 3), ("tara", 5), ("tara=", 5), ("tara=off,debug", 0),
                       ("tara=debug,tara=warn", 2), ("warn,tara=+3", 3), ("05", 5), ("6", None), ("+3", None), (" debug", None),
                       ("tara::star=debug", None), ("other=debug", None), ("tar=debug", None), ("debugg", None)):
        assert level(text) == want, (text, level(text))
    assert rust_level("other=debug", "tara::star") == 0 and rust_level("tar=debug", "tara::star") == 4
