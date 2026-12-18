"""The golden module `logging`: the level `try_init` and `try_init_dev` take from the environment variable (D9, ADR 002 row 8).
Class A. Levels are Rust's numbers: 0 off, 1 error, 2 warn, 3 info, 4 debug, 5 trace."""
import itertools

import golden as G
from model import logfilter as L

WORDS = ["trace", "debug", "info", "warn", "error", "off", "TRACE", "Debug", "iNFO", "0", "1", "2", "3", "4", "5", "05", "0000000000000000000005"]
REFUSED = ["6", "10", "15", "51", "tara=12", "-1", "-0", "1.0", "99999999999999999999999", "+3", "+", " ", "\t", " debug", "debug ", "de bug", "debugg", "deb", "warning",
           "none", "all", "fatal", "Tara", "tar", "taras", "tara::star", "tara::star=debug", "tara::sse=off,tara=debug", "taras=debug",
           "other=debug", "debug,other=off", "tara =debug", "tara= debug", "tara=debug ", "tara==debug", "tara=debug=info", "tara=6", "tara=+",
           "tara=-1", "tara=verbose", "=debug", "=", "tara:debug", "tara[span]=debug", "[span]=debug", "tara{x}=debug", "debug;info", "debug info",
           "d\u00e9bug", "तारा=debug", "debug,verbose", "verbose,debug", "\x00", "tara=debug,tara::spectral=off"]


def emit():
    L.self_checks()
    m = G.Module("logging")
    items = WORDS + ["tara", "tara="] + ["tara=" + w for w in WORDS] + ["tara=+3", "tara=+5"]
    few = ["", "debug", "error", "off", "tara", "tara=warn", "tara=OFF", "tara=+3"]
    values = ["", ",", ",,"] + items + [a + "," + b for a, b in itertools.product(few, few)] + [f"info,{a},{b}," for a, b in itertools.product(few, few)]
    for text in dict.fromkeys(values):
        if L.level(text) is None:
            raise ValueError(f"{text!r} should be read")
    for text in REFUSED:
        if L.level(text) is not None:
            raise ValueError(f"{text!r} should be refused")
    for fn, default in (("logging::try_init", 2), ("logging::try_init_dev", 4)):
        m.row(fn, "A", [G.NONE], [G.i(default)], "unset")
        for text in dict.fromkeys(values + REFUSED):
            lv = L.level(text)
            m.row(fn, "A", [G.s(text)], [G.i(default if lv is None else lv)], "refused: the default" if lv is None else "")
    return m
