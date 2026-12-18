"""Surface parity (port plan §6.2): every public item of tara 1.1.0 has its Cyrius name, or an ADR 002 row.

    python3 -I -B scripts/surface_parity.py .             # the gate: every landed module's items, and every public const
    python3 -I -B scripts/surface_parity.py . --complete  # M8: a module that has not landed fails too
    python3 -I -B scripts/surface_parity.py --self-test

The spec is read from its recorded facts, so this runs without rust-old/. D4's names:

- `pub fn f`                              -> `fn tara_f(`; in sse.rs `fn tara_sse_f(`; soorat's helpers `fn tara_soorat_f(`
- `impl T { pub fn m }`                   -> `fn tara_<t>_m(`
- `pub struct T` / `pub enum T`           -> `struct TaraT` / `enum TaraT`, its variants `TARA_<T>_<VARIANT>`
- `TaraError`                             -> `TARA_ERR_<VARIANT>` codes and `struct TaraError` (D7)
- `derive(PartialEq)`                     -> `fn tara_<t>_eq(`
- `derive(Serialize)` / `Deserialize`     -> `fn tara_<t>_to_json(` / `fn tara_<t>_from_json(`
- `Default`, derived or written           -> `fn tara_<t>_default(`
- `Display`, written or thiserror's       -> `fn tara_<t>_display(`
- a type that owns a Vec or a String      -> `fn tara_<t>_drop(` and `fn tara_<t>_clone(` (D8)
- `pub const X`                           -> `TARA_X`
- a `tracing` event                       -> the same level, target and message, given to `_tara_event` (D9)

RENAMED gives the names these rules do not, and NOT_CARRIED the items an ADR 002 row drops; an entry that matches nothing is
an error. The milestones and the landed modules are scripts/oracle/milestones.py's.
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "oracle"))

import milestones as MS  # noqa: E402
import rustsrc as R  # noqa: E402

RENAMED = {"fn logging.rs::try_init": "fn tara_log_init(", "fn logging.rs::try_init_dev": "fn tara_log_init_dev(",
           # its message is the error's text, which the port writes out after its kind
           "event star.rs::invalid: {err}": 'SK_WARN, "tara::star", "invalid parameter: "'}
NOT_CARRIED = {"impl From<std::io::Error> for TaraError": "ADR 002 row 3",
               "derive Debug": "ADR 002 row 13 (every type)"}
ERRORS = {"MathError": "MATH", "SpectralError": "SPECTRAL", "ModelError": "MODEL"}      # D7's codes


def snake(name):
    return re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", name).lower()


def items():
    """[(what, spec file, the name its milestone follows, the Cyrius text wanted)] of the whole public surface."""
    out = []
    for f in R.FILES:
        prefix = {"sse.rs": "tara_sse_", "integration/soorat.rs": "tara_soorat_"}.get(f, "tara_")
        types = {}
        for name, vis, derives, _, fields in R.structs(f):
            if vis == "pub":
                types[name] = derives
                out.append((f"struct {name}", f, name, f"struct Tara{name} "))
                if any(re.search(r"\b(Vec|String)\b", t) for _, _, t, _ in fields):
                    out += [(f"{name} owns memory", f, name, f"fn tara_{snake(name)}_{op}(") for op in ("drop", "clone")]
        for name, vis, derives, _, variants in R.enums(f):
            if vis != "pub":
                continue
            types[name] = derives
            if name == "TaraError":
                out.append((f"enum {name}", f, name, "struct TaraError "))
                out += [(f"{name}::{v}", f, name, f"TARA_ERR_{ERRORS.get(v, snake(v).upper())} ") for v, _, _ in variants]
                out.append((f"{name}'s Display", f, name, "fn tara_error_display("))
                continue
            out.append((f"enum {name}", f, name, f"enum Tara{name} "))
            out += [(f"{name}::{v}", f, name, f"TARA_{snake(name).upper()}_{snake(v).upper()} ") for v, _, _ in variants]
        for name, derives in types.items():
            t = "error" if name == "TaraError" else snake(name)
            for d, suffix in (("PartialEq", "eq"), ("Serialize", "to_json"), ("Deserialize", "from_json"), ("Default", "default")):
                if d in derives:
                    out.append((f"derive {d} for {name}", f, name, f"fn tara_{t}_{suffix}("))
        for owner, trait, name, vis, _, _, _ in R.fns(f):
            if trait:
                what = f"impl {trait} for {owner}"
                if what in NOT_CARRIED:
                    out.append((what, f, owner, None))
                elif trait in ("Default", "fmt::Display"):
                    out.append((what, f, owner, f"fn tara_{snake(owner)}_{'default' if trait == 'Default' else 'display'}("))
                else:
                    out.append((what, f, owner, "no rule"))
            elif vis == "pub" and owner in types:
                out.append((f"{owner}::{name}", f, owner, f"fn tara_{snake(owner)}_{name}("))
            elif vis == "pub" and not owner:
                out.append((f"fn {f}::{name}", f, name, f"fn {prefix}{name}("))
        out += [(f"const {f}::{n}", f, "const", f"TARA_{n} ") for n, vis, _, _, _ in R.consts(f) if vis == "pub"]
        target = "tara::" + f.removesuffix(".rs").replace("/", "::")
        out += [(f"event {f}::{fn}: {msg}", f, fn.split("::")[0], f'SK_{level.upper()}, "{target}", "{msg}"')
                for fn, level, msg, _ in R.events(f)]
    return [(what, f, name, RENAMED.get(what, want)) for what, f, name, want in out]


def check(src, landed, complete=False):
    """(problems, {milestone: [carried, all]}) against the Cyrius text `src`, for the landed modules."""
    problems, tally = [], {}
    every = items()
    flat = re.sub(r"\s+", " ", src)
    has = lambda what, want: want in flat if what.startswith("event ") else re.search(
        r"(?m)^\s*(?:public |pub )?(?:const )?" + re.escape(want.rstrip(" (")) + r"(?=[\s(<{=;])", src)
    for what, f, name, want in every:
        ms = "M0" if name == "const" else MS.of(f, name)
        t = tally.setdefault(ms, [0, 0])
        t[1] += 1
        if want is None:                                  # an ADR 002 row
            t[0] += 1
        elif want == "no rule":
            problems.append(f"UNKNOWN: {what}: no naming rule covers it")
        elif has(what, want):
            t[0] += 1
        elif name == "const" or landed(f, name):
            problems.append(f"MISSING: {what}: no `{want.strip()}` in src/")
        elif complete:
            problems.append(f"NOT LANDED ({ms}): {what}")
    whats = {w for w, *_ in every}
    problems += [f"STALE: {k} names no item of the spec" for k in (*RENAMED, *NOT_CARRIED)
                 if k not in whats and not k.startswith("derive ")]
    return problems, tally


def self_test():
    """The gate on made-up libraries: all of it, one name short, and nothing landed."""
    full = "\n".join(f"{w} x" if w and not w.endswith("(") else f"{w})" for _, _, _, w in items() if w)
    assert check(full, lambda f, n: True, complete=True)[0] == [], check(full, lambda f, n: True)[0][:3]
    cases = 1
    for drop in ("fn tara_sse_t_bgb(", "TARA_SPECTRAL_CLASS_G ", "fn tara_star_from_json(", "fn tara_evolution_track_drop(",
                 "TARA_L_SUN ", "TARA_ERR_MATH ", "fn tara_log_init(", "fn tara_stellar_type_from_kw(", "TARA_PP_BRANCH_PP_II ", 'SK_TRACE, "tara::spectral", '):
        assert drop in full, drop
        line = next(ln for ln in full.split("\n") if ln.startswith(drop))
        got = check(full.replace(line + "\n", ""), lambda f, n: True)[0]
        assert len(got) == 1 and got[0].startswith("MISSING"), (drop, got)
        cases += 1
    nothing = check("", lambda f, n: False)[0]
    assert len(nothing) == 31 and all("const" in p for p in nothing), len(nothing)
    print(f"surface_parity --self-test: ok ({cases + 1} cases)")
    return 0


def main(argv):
    if argv[1:] == ["--self-test"]:
        return self_test()
    if not argv[1:] or argv[1].startswith("-") or argv[2:] not in ([], ["--complete"]):
        print(__doc__.split("\n\n")[1], file=sys.stderr)
        return 2
    src = "\n".join(p.read_text(encoding="utf-8") for p in sorted((Path(argv[1]) / "src").rglob("*.cyr")))
    problems, tally = check(src, MS.landed, complete=argv[2:] == ["--complete"])
    for p in problems:
        print("  " + p)
    parts = ", ".join(f"{m} {tally[m][0]}/{tally[m][1]}" for m in sorted(tally))
    print(f"surface parity: {sum(t[0] for t in tally.values())} of {sum(t[1] for t in tally.values())} items carried ({parts}); "
          f"{len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
