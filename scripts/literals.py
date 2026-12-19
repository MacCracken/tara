"""Every float literal in src/ has the binary64 value of a literal in its Rust counterpart (D19).

    python3 -I -B scripts/literals.py --check .       # every src/*.cyr against the spec's facts
    python3 -I -B scripts/literals.py --complete .    # also: every literal of a named spec file appears in src/
    python3 -I -B scripts/literals.py --self-test     # the checker catches each kind of slip it is for

Cyrius has no exponent form, so the spec's ~540 exponent literals are rewritten positionally, where a dropped or an extra
zero is easy to miss and still compiles. A hand-written module names its spec files in a header line:

    # spec: star.rs, classification.rs

Each of its float literals must then round to the same binary64 as a literal of those files: of the Rust fn it ports,
when the Cyrius fn's name ends with that fn's name (`_tara_sse_lalpha` ports `lalpha`), and otherwise of any fn or const
in the files. A literal the port needs and the spec does not spell carries `# lit: <reason>` on its line. A bridge has no Rust
text (ADR 006): it names its model in scripts/oracle/model/ instead, `# model: optics.py`, whose literals stand in for the spec's.
Files gen.py generates are checked against the spec's consts. The spec comes from the record (spec_facts.txt).
"""
import ast
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "oracle"))

import gen  # noqa: E402
import mpfr_ref as M  # noqa: E402
import rustsrc as R  # noqa: E402

_FLOAT = re.compile(r"(?<![\w.])\d[\d_]*\.\d[\d_]*(?![\w.])")
_STRING = re.compile(r'"(?:[^"\\]|\\.)*"')


def cyr_literals(text):
    """[(line number, fn name or "", literal text, the line's comment)] of a Cyrius file's float literals."""
    out, fn = [], ""
    for n, line in enumerate(text.splitlines(), 1):
        code = _STRING.sub('""', line)
        code, _, comment = code.partition("#")
        m = re.match(r"\s*(?:public |private |pub )?(?:const )?fn (\w+)", code)
        if m:
            fn = m.group(1)
        out += [(n, fn, t, comment.strip()) for t in _FLOAT.findall(code)]
        if line.startswith("}"):
            fn = ""
    return out


def value(text):
    return M.bits(M.from_decimal(text.replace("_", "").lstrip("-")))


def spec_literals(files):
    """({fn's last name: the set of its literals' bits}, the bits of every literal and const of the files)."""
    by_fn, every = {}, set()
    for f in files:
        for owner, texts in R.float_literals(f).items():
            name = owner.split("::")[-1]
            by_fn.setdefault(name, set()).update(map(value, texts))
            every.update(map(value, texts))
        for _, _, _, _, texts in R.consts(f):
            every.update(map(value, texts or []))
    return by_fn, every


def model_literals(name):
    """The same two of a model's Python: a function may use its own floats and those outside every function."""
    tree = ast.parse((HERE / "oracle" / "model" / name).read_text(encoding="utf-8"))
    floats = lambda node: {M.bits(abs(x.value)) for x in ast.walk(node) if isinstance(x, ast.Constant) and isinstance(x.value, float)}
    fns = {x.name: floats(x) for x in tree.body if isinstance(x, ast.FunctionDef)}
    outside = set().union(*(floats(x) for x in tree.body if not isinstance(x, ast.FunctionDef)))
    return {fn: own | outside for fn, own in fns.items()}, outside.union(*fns.values())


def ported_fn(cyr_fn, names):
    """The Rust fn a Cyrius fn is named after: the longest one its name ends with, after an underscore."""
    hits = [r for r in names if cyr_fn.endswith("_" + r)]
    return max(hits, key=len) if hits else None


def check_module(name, text, spec=None):
    """The problems of one hand-written file, and the literal bits it uses. `spec` stands in for the record in tests."""
    problems = []
    m = re.search(r"^# spec: (.+)$", text, re.M)
    files = [f.strip() for f in m.group(1).split(",")] if m else []
    if spec is None and any(f not in R.FILES for f in files):
        return [f"{name}: `# spec:` names a file the spec has not: {files}"], set()
    by_fn, every = spec or spec_literals(files)
    model = re.search(r"^# model: (\w+\.py)$", text, re.M)
    if model:
        by_fn, every = model_literals(model.group(1))
        files = [model.group(1)]
    lits = cyr_literals(text)
    for n, fn, t, comment in lits:
        if re.match(r"lit: \S", comment):
            continue
        if not files:
            problems.append(f"{name}:{n}: {t}, and the file has no `# spec:` line")
            continue
        port = ported_fn(fn, by_fn)
        if value(t) in (by_fn[port] if port else every):
            continue
        where = f"fn {port}" if port else ", ".join(files)
        near = [x for x in every if M.from_bits(x) and abs(M.from_decimal(t) / M.from_bits(x)) in (10.0, 0.1, 100.0, 0.01)]
        hint = f" ({M.from_bits(near[0])!r} is: a power of ten off)" if near else ""
        problems.append(f"{name}:{n}: {t} is no literal of the spec's {where}{hint}")
    return problems, {value(t) for _, _, t, _ in lits}


def self_test():
    spec = ({"lalpha": {value("6.67430e-11"), value("0.5")}, "lbeta": {value("1.2e-3")}},
            {value("6.67430e-11"), value("0.5"), value("1.2e-3"), value("7.25")})
    head = "# spec: sse.rs\n"
    cases = [  # (text, problems wanted)
        ("fn _tara_sse_lalpha(x: f64): f64 {\n    return 0.0000000000667430 * x;\n}\n", 0),
        ("fn _tara_sse_lalpha(x: f64): f64 {\n    return 0.000000000667430 * x;\n}\n", 1),     # a zero dropped
        ("fn _tara_sse_lalpha(x: f64): f64 {\n    return 0.0000000000667431 * x;\n}\n", 1),    # a digit changed
        ("fn _tara_sse_lalpha(x: f64): f64 {\n    return 0.0012 * x;\n}\n", 1),                # another fn's literal
        ("fn _tara_sse_lbeta(x: f64): f64 {\n    return 0.0012 * x;\n}\n", 0),
        ("fn _tara_sse_other(x: f64): f64 {\n    return 7.25 * x;\n}\n", 0),                   # a const of the file
        ("fn _tara_sse_lbeta(x: f64): f64 {\n    return 3.5 * x;   # lit: the port's own\n}\n", 0),
        ("fn _tara_sse_lbeta(x: f64): f64 {\n    return 3.5 * x;   # lit:\n}\n", 1),           # no reason given
        ('fn _tara_sse_lbeta(): i64 {\n    return f("9.75");   # 9.75\n}\n', 0)]              # strings and comments
    for k, (text, want) in enumerate(cases):
        got, _ = check_module("case", head + text, spec)
        if len(got) != want:
            raise SystemExit(f"literals --self-test: case {k} gave {got}, wanted {want} problems")
    got, _ = check_module("case", cases[0][0])
    if len(got) != 1:
        raise SystemExit("literals --self-test: a file without a `# spec:` line passed")
    bridge = "# model: optics.py\nfn tara_optics_luminous_efficacy(x: f64): f64 {\n    return %s * x;\n}\n"
    for text, want in (("683.0", 0), ("0.000000005", 0), ("683.002", 1), ("0.00000005", 1), ("12.92", 1)):   # the last is gamma's
        if len(check_module("case", bridge % text)[0]) != want:
            raise SystemExit(f"literals --self-test: a bridge's {text} is not judged by its model")
    print(f"literals --self-test: {len(cases) + 6} cases pass")
    return 0


def main(argv):
    if argv[1:] == ["--self-test"]:
        return self_test()
    if len(argv) != 3 or argv[1] not in ("--check", "--complete"):
        print(__doc__.split("\n\n")[1], file=sys.stderr)
        return 2
    root = Path(argv[2])
    generated = {path: files for path, files, _ in gen.FILES}
    problems, used, named, count, hand = [], {}, set(), 0, 0
    for path in sorted((root / "src").rglob("*.cyr")):
        rel, text = str(path.relative_to(root)), path.read_text(encoding="utf-8")
        lits = cyr_literals(text)
        count += len(lits)
        if rel in generated:
            want = {value(t) for f in R.FILES for c in R.consts(f) for t in (c[4] or [])}
            want |= {M.bits(abs(c[3])) for f in R.FILES for c in R.consts(f) if isinstance(c[3], float)}
            want.add(value(gen.STD_PI[1]))
            problems += [f"{rel}:{n}: {t} is no const of the spec" for n, _, t, _ in lits if value(t) not in want]
            continue
        if not lits:
            continue
        hand += 1
        found, bits = check_module(rel, text)
        problems += found
        m = re.search(r"^# spec: (.+)$", text, re.M)
        for f in (x.strip() for x in m.group(1).split(",")) if m else ():
            named.add(f)
            used.setdefault(f, set()).update(bits)
    if argv[1] == "--complete":
        for f in sorted(named):
            for owner, texts in R.float_literals(f).items():
                problems += [f"{f}: fn {owner}'s literal {t} appears in no ported file" for t in texts
                             if value(t) not in used[f]]
    for p in problems:
        print("  " + p)
    print(f"literals {argv[1]}: {count} float literals in src/ ({hand} hand-written files with any), {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
