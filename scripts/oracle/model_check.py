"""The model against the Rust text it transcribes, function by function (D3).

    python3 -I -B scripts/oracle/model_check.py      # exit 1 on a difference not listed in ALLOWED

For every library fn of the modelled files, its Python twin must spell the same float literals (as binary64 values, with their
counts) and make the same number of calls to each math method and to each fn of these files. A dropped term, a changed
digit, a wrong exponent or a call to the neighbouring function shows here; a swapped operand does not, and is what the
Fortran comparison, the pinned rows and the ported tests are for. ALLOWED holds the places where the two languages must differ.
"""
import ast
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import mpfr_ref as M  # noqa: E402
import rustsrc as R  # noqa: E402

FILES = {"star.rs": "star.py", "classification.rs": "classification.py", "luminosity.rs": "luminosity.py",
         "atmosphere.rs": "atmosphere.py", "spectral.rs": "spectral.py", "bridge.rs": "bridge.py",
         "nucleosynthesis.rs": "nucleosynthesis.py", "evolution.rs": "evolution.py", "sse.rs": "sse.py", "sse/giant.rs": "giant.py", "sse/track.rs": "track.py", "sse/hrdiag.rs": "hrdiag.py",
         "sse/evolv.rs": "evolv.py", "integration/soorat.rs": "soorat.py"}
MATH = {"powf": "powf", "powi": "powi", "log10": "log10", "ln": "ln", "exp": "exp", "exp_m1": "exp_m1", "sqrt": "sqrt",
        "abs_": "abs", "max_": "max", "min_": "min", "clamp": "clamp"}
CLASSES = {"GbCoeffs": "GbCoeffs::new", "SseModel": "SseModel::new"}

# Rust fn → why it has no Python twin of its own.
NO_TWIN = {
    "<SpectralClass as fmt::Display>::fmt": "a variant is its name",
    "xg_slice": "a const fn: rustsrc evaluates XG1 ... XG62", "default_reimers_eta": "SseOptions' default argument",
    "default_helium_wind": "SseOptions' default argument", "SseOptions::without_winds": "SseOptions(reimers_eta=0.0)",
    "<SseOptions as Default>::default": "SseOptions()", "invalid_state": "INVALID_STATE",
    "StellarType::kw": "the model's types are kw numbers", "StellarType::from_kw": "the same",
    "evolve": "a wrapper of SseModel", "evolve_with": "a wrapper of SseModel",
    "evolve_helium_star": "a wrapper of SseModel", "evolve_helium_star_with": "a wrapper of SseModel",
    "timescales": "a wrapper of SseModel", "SseModel::evolve": "evolve_with with SseOptions()",
    "<StarField as Default>::default": "StarField.new()", "SseModel::metallicity": "coeffs.z", "SseModel::evolve_helium_star": "its _with form with SseOptions()"}
# (file, Rust fn) → {name or "literals": (Rust count − Python count or the literals' difference, reason)}.
ALLOWED = {
    ("sse/giant.rs", "GbCoeffs::new"): "its three folds are one `horner` here, so 0.0 is spelled twice less",
    ("sse/track.rs", "star"): "the Track's three zeroed arrays and two zeroed times are Track() here",
    ("sse/evolv.rs", "evolve"): "the zeroed state is one chained assignment, and Vars' first `star` goes through set_track",
    ("sse.rs", "SseModel::evolve_with"): "`map_or_else(invalid_state, …)` is [0] here: a run always has one state",
    ("sse.rs", "SseModel::evolve_helium_star_with"): "the same",
    ("sse.rs", "to_stellar_state"): "the stellar type's two conversions are kw itself",
    ("sse.rs", "SseModel::evolve_track"): "INVALID_STATE is a value here",
    ("sse/hrdiag.rs", "core_reaches_total_mass"): "an event is (time, kind, fraction), so early events spell a 0.0",
    ("integration/soorat.rs", "EvolutionTrack::push_snapshot"): "a Vec's push is a list's append",
    ("integration/soorat.rs", "EvolutionTrack::is_empty"): "a list's truth",
    ("integration/soorat.rs", "EvolutionTrack::from_sse_ms"): "the same, and Rust's calls are by way of `sse::`",
    ("integration/soorat.rs", "SpectralProfile::from_star_blackbody"): "the fold over f64::max is a loop over max_",
    ("integration/soorat.rs", "StarField::push"): "a Vec's push is a list's append",
    ("integration/soorat.rs", "StarField::is_empty"): "a list's truth",
    ("sse/hrdiag.rs", "giant"): "the early AGB's core mass starts at one 0.0 here, not one a branch",
}


def python_fns(path):
    """{qualified name: (literals' bits counted, calls counted)} of a module's functions, nested ones in their parent."""
    out = {}

    def visit(node, owner):
        for n in node.body:
            if isinstance(n, ast.ClassDef):
                visit(n, n.name + "::")
            elif isinstance(n, ast.FunctionDef):
                lits, calls = Counter(), Counter()
                for x in ast.walk(n):
                    if isinstance(x, ast.Constant) and type(x.value) is float:
                        lits[M.bits(x.value)] += 1
                    if isinstance(x, ast.Call):
                        f = x.func
                        name = f.id if isinstance(f, ast.Name) else f.attr
                        if isinstance(f, ast.Attribute) and name == "new" and isinstance(f.value, (ast.Name, ast.Attribute)):
                            name = (f.value.id if isinstance(f.value, ast.Name) else f.value.attr) + "::new"
                        calls[MATH.get(name) or CLASSES.get(name) or name] += 1
                out[owner + n.name] = (lits, calls)
    visit(ast.parse(path.read_text(encoding="utf-8")), "")
    return out


def twin(rust, file, py):
    """The Python name of a Rust fn: the same, but the constructors are GbCoeffs' module fn `new` and SseModel's
    `__init__`."""
    rust = {"GbCoeffs::new": "new", "SseModel::new": "SseModel::__init__"}.get(rust, rust)
    return rust if rust in py else None


def main():
    known = {n.split("::")[-1] for f in FILES for n in R.fn_calls(f)} | set(MATH.values()) | {
        "GbCoeffs::new", "MsPoint::new", "SseModel::new"}
    fns = same = 0
    problems, used = [], set()
    for file, name in FILES.items():
        py = python_fns(HERE / "model" / name)
        lits, calls = R.float_literals(file), R.fn_calls(file)
        for rust in calls:
            t = twin(rust, file, py)
            if t is None:
                if rust in NO_TWIN:
                    used.add(rust)
                else:
                    problems.append(f"{file}: {rust} has no twin in model/{name}")
                continue
            fns += 1
            want_l = Counter(M.bits(M.from_decimal(x)) for x in lits.get(rust, []))
            got_l, got_c = py[t]
            want_c = Counter(calls[rust])
            got_c = Counter({k: v for k, v in got_c.items() if k in known and k not in ("new", "state")})
            diff = {f"{M.from_bits(b)!r}": want_l[b] - got_l[b] for b in want_l.keys() | got_l.keys() if want_l[b] != got_l[b]}
            diff |= {f"{k}()": want_c[k] - got_c[k] for k in want_c.keys() | got_c.keys() if want_c[k] != got_c[k]}
            if not diff:
                same += 1
            elif (file, rust) in ALLOWED:
                used.add((file, rust))
                print(f"  allowed: {file} {rust}: Rust less Python {dict(sorted(diff.items()))}: {ALLOWED[file, rust]}")
            else:
                problems.append(f"{file}: {rust}: Rust less Python {dict(sorted(diff.items()))}")
    for k in [k for k in (*ALLOWED, *NO_TWIN) if k not in used]:
        problems.append(f"{k}: listed as an exception, and not one")
    for p in problems:
        print("  " + p)
    print(f"model_check: {fns} functions, {same} with identical literals and calls, {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
