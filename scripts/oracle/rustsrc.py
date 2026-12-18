"""Reads tara 1.1.0's Rust text in rust-old/ (the functional spec; ADR 001): never compiled or run.

The text is tokenized and its items parsed; a form a reader does not understand raises, so nothing the spec defines is
skipped silently. Every public reader is a spec fact (spec_facts.py): tools call it and get the recorded answer, and only
`spec_facts.py --check` / `--freeze` read the text.

Files are named relative to rust-old/src ("star.rs", "sse/giant.rs"). Library code excludes `#[cfg(test)] mod tests`.
A float literal is kept as its decimal text without `_` or suffix ("6.67430e-11"), which mpfr_ref.from_decimal rounds.
"""
import functools
import hashlib
import re
from pathlib import Path

import mpfr_ref as M
from spec_facts import RUST, fact

SRC = RUST / "src"

FILES = ["atmosphere.rs", "bridge.rs", "classification.rs", "constants.rs", "error.rs", "evolution.rs",
         "integration/mod.rs", "integration/soorat.rs", "lib.rs", "logging.rs", "luminosity.rs", "nucleosynthesis.rs",
         "spectral.rs", "sse.rs", "sse/evolv.rs", "sse/giant.rs", "sse/hrdiag.rs", "sse/tables.rs", "sse/track.rs",
         "star.rs"]


def _each_file():
    return [(f,) for f in FILES]


# ── tokens ──────────────────────────────────────────────────────────────────────────────────────────────────────────

_TOKEN = re.compile(r"""
    (?P<space>\s+)
  | (?P<comment>//[^\n]*)
  | (?P<raw>r(?P<hash>\#*)"(?:.|\n)*?"(?P=hash))
  | (?P<str>b?"(?:[^"\\]|\\.)*")
  | (?P<char>b?'(?:[^'\\]|\\(?:u\{[0-9a-fA-F]+\}|x[0-9a-fA-F]{2}|.))')
  | (?P<life>'[A-Za-z_]\w*)
  | (?P<num>0x[0-9a-fA-F_]+(?:[ui](?:8|16|32|64|128|size))?
          |\d[\d_]*(?:\.\d[\d_]*|\.(?![.\w]))?(?:[eE][+-]?\d[\d_]*)?(?:f32|f64|[ui](?:8|16|32|64|128|size))?)
  | (?P<id>[A-Za-z_]\w*)
  | (?P<op>->|=>|::|\.\.=|\.\.|&&|\|\||==|!=|<=|>=|[-+*/%^&|]=|[-+*/%^!&|=<>@.,;:\#$?~(){}\[\]])
""", re.X)


def tokens(text):
    """[(kind, text)], comments and whitespace dropped. `t.0.1` is read as two tuple fields, not a float."""
    out, at = [], 0
    while at < len(text):
        if text.startswith("/*", at):
            raise ValueError(f"a block comment: {text[at:at + 40]!r}")
        m = _TOKEN.match(text, at)
        if not m:
            raise ValueError(f"no token at {text[at:at + 40]!r}")
        kind, tok = "raw" if m["raw"] else m.lastgroup, m.group()
        if kind == "num" and out and out[-1] == ("op", "."):
            tok = re.match(r"\d+", tok).group()
        at += len(tok)
        if kind not in ("space", "comment"):
            out.append((kind, tok))
    return out


_CLOSE = {"(": ")", "[": "]", "{": "}"}


def _skip(toks, k):
    """The index after the bracket group opening at k."""
    stack = []
    while k < len(toks):
        kind, t = toks[k]
        if kind == "op" and t in _CLOSE:
            stack.append(_CLOSE[t])
        elif kind == "op" and t in ")]}":
            if stack.pop() != t:
                raise ValueError("unbalanced brackets")
            if not stack:
                return k + 1
        k += 1
    raise ValueError("unterminated group")


def _split(toks, sep=","):
    """Split at depth 0, with `<` `>` counted as brackets (types and parameters, where they are never comparisons)."""
    out, cur, depth = [], [], 0
    for kind, t in toks:
        if kind == "op":
            depth += t in "([{<"
            depth -= t in ")]}>"
            if t == sep and depth == 0:
                out.append(cur)
                cur = []
                continue
        cur.append((kind, t))
    return out + [cur] if cur else out


def _text(toks):
    """Canonical text: a space only between two words."""
    out = ""
    for kind, t in toks:
        if out and kind in ("id", "num", "life") and re.search(r"\w$", out):
            out += " "
        out += t
    return out


def is_float(num):
    return not num.startswith("0x") and (re.search(r"f(32|64)$", num) or re.search(r"[.eE]", num)) is not None


def decimal_text(num):
    """A float literal's decimal text: no separators, no suffix, no trailing point."""
    return re.sub(r"f(32|64)$", "", num).replace("_", "").rstrip(".")


# ── items ───────────────────────────────────────────────────────────────────────────────────────────────────────────

@functools.cache
def _file_tokens(path):
    return tuple(tokens((RUST / path).read_text(encoding="utf-8")))


def _items(toks, where, owner="", trait=""):
    """The items of a block as dicts: kind, name, vis, attrs, owner, trait, and head / body token lists."""
    out, k = [], 0
    while k < len(toks):
        attrs = []
        while toks[k] == ("op", "#"):
            j = k + 1 + (toks[k + 1] == ("op", "!"))
            end = _skip(toks, j)
            attrs.append(_text(toks[j + 1:end - 1]))
            k = end
            if k == len(toks):
                return out
        vis = ""
        if toks[k] == ("id", "pub"):
            vis, k = "pub", k + 1
            if toks[k] == ("op", "("):
                end = _skip(toks, k)
                vis, k = "pub" + _text(toks[k:end]), end
        start = k
        while toks[k][1] in ("const", "unsafe", "extern") and toks[k + 1][1] in ("fn", "unsafe", "extern"):
            k += 1
        kw = toks[k][1]
        if kw not in ("const", "static", "fn", "struct", "enum", "impl", "mod", "use", "type"):
            raise ValueError(f"{where}: an item this reader does not parse: {_text(toks[k:k + 8])!r}")
        head = []
        while toks[k][1] not in (";", "{", "=") or toks[k][0] != "op":
            if toks[k][1] in ("(", "["):
                end = _skip(toks, k)
                head += toks[k:end]
                k = end
            else:
                head.append(toks[k])
                k += 1
        body = None
        if toks[k][1] == "=":
            end = k
            while toks[end] != ("op", ";"):
                end = _skip(toks, end) if toks[end][1] in _CLOSE else end + 1
            body, k = list(toks[k + 1:end]), end + 1
        elif toks[k][1] == "{" and kw != "use":
            end = _skip(toks, k)
            body, k = list(toks[k + 1:end - 1]), end
        elif kw == "use":
            while toks[k] != ("op", ";"):
                k += 1
            k += 1
        else:
            k += 1
        name = "" if kw in ("impl", "use") else head[[t for _, t in head].index(kw) + 1][1]
        item = dict(kind=kw, name=name, vis=vis, attrs=attrs, owner=owner, trait=trait, head=head, body=body,
                    const_fn=kw == "fn" and toks[start][1] == "const")
        if "cfg(test)" in attrs:
            item["kind"] = "tests"
        out.append(item)
        if kw == "impl":
            names = [t for _, t in head[1:]]
            tr, ty = (_text(head[1:names.index("for") + 1]), _text(head[names.index("for") + 2:])) if "for" in names \
                else ("", _text(head[1:]))
            out += _items(body, where, ty, tr)
    return out


@functools.cache
def _lib_items(file):
    return tuple(i for i in _items(_file_tokens(f"src/{file}"), file) if i["kind"] != "tests")


# ── constants ───────────────────────────────────────────────────────────────────────────────────────────────────────

def _const_item(file, name):
    for i in _lib_items(file):
        if i["kind"] == "const" and i["name"] == name:
            return i
    raise KeyError(f"{file}: no const {name}")


def _eval(toks, file):
    """A constant expression's value: floats in binary64 in the source's operation order, arrays as lists."""
    pos = 0

    def peek():
        return toks[pos][1] if pos < len(toks) else None

    def take(want=None):
        nonlocal pos
        kind, t = toks[pos]
        if want and t != want:
            raise ValueError(f"{file}: expected {want!r}, got {t!r} in {_text(toks)!r}")
        pos += 1
        return kind, t

    def expr():
        x = term()
        while peek() in ("+", "-"):
            op, y = take()[1], term()
            x = x + y if op == "+" else x - y
        return x

    def term():
        x = unary()
        while peek() in ("*", "/"):
            op, y = take()[1], unary()
            if not (isinstance(x, float) and isinstance(y, float)):
                raise ValueError(f"{file}: integer arithmetic in {_text(toks)!r}")
            x = x * y if op == "*" else x / y
        return x

    def unary():
        if peek() == "-":
            take()
            return -unary()
        return atom()

    def atom():
        kind, t = take()
        if kind == "num":
            return M.from_decimal(decimal_text(t)) if is_float(t) else int(t.replace("_", ""))
        if t == "(":
            x = expr()
            take(")")
            return x
        if t == "[":
            out = []
            while peek() != "]":
                out.append(expr())
                if peek() != "]":
                    take(",")
            take("]")
            return out
        if kind != "id":
            raise ValueError(f"{file}: {t!r} in {_text(toks)!r}")
        path = [t]
        while peek() == "::":
            take()
            path.append(take()[1])
        if path[0] == "Self":
            return path[1]
        if path == ["xg_slice"]:
            take("(")
            first = expr()
            take(")")
            return ("xg_slice", first)
        src = {("tables",): "sse/tables.rs", (): file}[tuple(path[:-1])]
        x = _eval(tuple(_const_item(src, path[-1])["body"]), src)
        if peek() == "[":
            take()
            x = x[expr()]
            take("]")
        return x

    x = expr()
    if pos != len(toks):
        raise ValueError(f"{file}: trailing tokens in {_text(toks)!r}")
    return x


def _literal_texts(toks):
    """The signed decimal texts of a literal or an array of literals, or None for any other expression."""
    body = toks[1:-1] if toks and toks[0][1] == "[" and toks[-1][1] == "]" else toks
    out = []
    for part in _split(body):
        sign = part[0][1] == "-"
        rest = part[sign:]
        if len(rest) != 1 or rest[0][0] != "num" or not is_float(rest[0][1]):
            return None
        out.append("-" * sign + decimal_text(rest[0][1]))
    return out


@fact(_each_file)
def consts(file):
    """Every `const` item of the library code: (name, visibility, type, value, literal texts or None). An f64 value is
    the correctly rounded binary64 of the expression's literals, in its operation order."""
    out = []
    for i in _lib_items(file):
        if i["kind"] == "static":
            raise ValueError(f"{file}: a static item")
        if i["kind"] != "const":
            continue
        ty = _text(i["head"][3:])
        value = _eval(tuple(i["body"]), file)
        if isinstance(value, tuple):                  # xg_slice(first): the array type's length says how many
            n = int(re.fullmatch(r"\[f64;(\d+)\]", ty).group(1))
            value = _eval(tuple(_const_item("sse/tables.rs", "XG")["body"]), "sse/tables.rs")[value[1] - 1:][:n]
        m = re.fullmatch(r"\[\w+;(\d+)\]", ty)
        if m and len(value) != int(m.group(1)):
            raise ValueError(f"{file}: {i['name']} has {len(value)} elements, not {m.group(1)}")
        texts = _literal_texts(i["body"])
        if texts is not None:
            flat = value if isinstance(value, list) else [value]
            if [M.bits(M.from_decimal(t)) for t in texts] != [M.bits(x) for x in flat]:
                raise ValueError(f"{file}: {i['name']}: two readings of its literals differ")
        out.append((i["name"], i["vis"], ty, value, texts))
    return out


# ── the surface ─────────────────────────────────────────────────────────────────────────────────────────────────────

def _derives(item):
    return [d for a in item["attrs"] if a.startswith("derive(") for d in a[7:-1].split(",") if d]


def _members(body):
    """A struct body's or enum body's members as (attributes, tokens)."""
    out = []
    for part in _split(body):
        attrs, k = [], 0
        while k < len(part) and part[k] == ("op", "#"):
            end = _skip(part, k + 1)
            attrs.append(_text(part[k + 2:end - 1]))
            k = end
        if part[k:]:
            out.append((attrs, part[k:]))
    return out


@fact(_each_file)
def fns(file):
    """Every library fn: (impl type, trait, name, visibility, [(parameter, type)], return type, attributes)."""
    out = []
    for i in _lib_items(file):
        if i["kind"] != "fn":
            continue
        head = i["head"]
        k = next(n for n, t in enumerate(head) if t == ("op", "("))
        end = _skip(head, k)
        params = []
        for p in _split(head[k + 1:end - 1]):
            t = _text(p)
            if ":" not in t or t.startswith("&"):
                params.append(("self", t))
            else:
                c = [x for _, x in p].index(":")
                params.append((_text(p[:c]), _text(p[c + 1:])))
        ret = _text(head[end + 1:]) if len(head) > end else ""
        out.append((i["owner"], i["trait"], i["name"], i["vis"], params, ret, i["attrs"]))
    return out


@fact(_each_file)
def structs(file):
    """Every struct: (name, visibility, derives, non_exhaustive, [(field, visibility, type, serde attribute)])."""
    out = []
    for i in _lib_items(file):
        if i["kind"] != "struct":
            continue
        fields = []
        for attrs, toks in _members(i["body"]):
            vis = ""
            if toks[0][1] == "pub":
                end = _skip(toks, 1) if toks[1][1] == "(" else 1
                vis, toks = _text(toks[:end]), toks[end:]
            if toks[1][1] != ":":
                raise ValueError(f"{file}: {i['name']}: field {_text(toks)!r}")
            fields.append((toks[0][1], vis, _text(toks[2:]), next((a for a in attrs if a.startswith("serde(")), "")))
        out.append((i["name"], i["vis"], _derives(i), "non_exhaustive" in i["attrs"], fields))
    return out


@fact(_each_file)
def enums(file):
    """Every enum: (name, visibility, derives, non_exhaustive, [(variant, payload, attributes)]) in order."""
    out = []
    for i in _lib_items(file):
        if i["kind"] != "enum":
            continue
        variants = []
        for attrs, toks in _members(i["body"]):
            payload = _text(toks[1:])          # "(String)", "{fraction:f64}" or ""
            if toks[0][0] != "id" or (payload and payload[0] not in "({"):
                raise ValueError(f"{file}: {i['name']}: variant {_text(toks)!r}")
            variants.append((toks[0][1], payload, attrs))
        out.append((i["name"], i["vis"], _derives(i), "non_exhaustive" in i["attrs"], variants))
    return out


# ── inside the bodies ───────────────────────────────────────────────────────────────────────────────────────────────

def _bodies(file):
    """(owner, body tokens) of every library fn, the owner as `Type::name` or `name`."""
    for i in _lib_items(file):
        if i["kind"] == "fn":
            ty = i["owner"] if not i["trait"] else f"<{i['owner']} as {i['trait']}>"
            yield (f"{ty}::" if ty else "") + i["name"], i["body"]


@fact(_each_file)
def float_literals(file):
    """{fn: [decimal text]} of every float literal in a library fn's body, in source order (a const's are in consts)."""
    out = {}
    for owner, body in _bodies(file):
        lits = [decimal_text(t) for kind, t in body if kind == "num" and is_float(t)]
        if lits:
            if owner in out:
                raise ValueError(f"{file}: fn {owner} twice")
            out[owner] = lits
    return out


@fact(_each_file)
def method_calls(file):
    """{method: count} of the math methods called in library fns."""
    names = ("powf", "powi", "log10", "ln", "exp", "exp_m1", "sqrt", "abs", "max", "min", "clamp", "is_nan", "is_finite",
             "to_bits")
    out = {}
    for _, body in _bodies(file):
        for k in range(len(body) - 2):
            if body[k] == ("op", ".") and body[k + 1][1] in names and body[k + 2] == ("op", "("):
                out[body[k + 1][1]] = out.get(body[k + 1][1], 0) + 1
    return {n: out[n] for n in names if n in out}


@fact(_each_file)
def fn_calls(file):
    """{fn: {callee: count}} of every library fn of a file: the math methods it calls, and the crate's own fns (by their
    last name; `new` and `default` by their type, as `GbCoeffs::new`). SSE files and the others call only their own kind."""
    kin = [f for f in FILES if f.startswith("sse") == file.startswith("sse")]
    own = {i["name"] for f in kin for i in _lib_items(f) if i["kind"] == "fn"}
    own -= {"new", "default"}
    math = {"powf", "powi", "log10", "ln", "exp", "exp_m1", "sqrt", "abs", "max", "min", "clamp"}
    out = {}
    for owner, body in _bodies(file):
        n = out.setdefault(owner, {})
        for k in range(len(body) - 1):
            if body[k][0] != "id" or body[k + 1] != ("op", "("):
                continue
            before = body[k - 1] if k else None
            name, method = body[k][1], before == ("op", ".")
            if name == "new" and before == ("op", "::"):
                name = f"{body[k - 2][1]}::new"
                if not any(i["owner"] == body[k - 2][1] and i["name"] == "new" for f in kin for i in _lib_items(f)):
                    continue
            elif not (name in own or method and name in math):
                continue
            n[name] = n.get(name, 0) + 1
    return {o: dict(sorted(n.items())) for o, n in out.items()}


@fact(_each_file)
def powi_exponents(file):
    """[(fn, exponent)] of every `.powi(n)` in library fns; an exponent that is no integer literal raises."""
    out = []
    for owner, body in _bodies(file):
        for k in range(len(body) - 2):
            if body[k:k + 3] == [("op", "."), ("id", "powi"), ("op", "(")]:
                arg = _text(body[k + 3:_skip(body, k + 2) - 1])
                if not re.fullmatch(r"-?\d+", arg):
                    raise ValueError(f"{file}: {owner}: powi({arg})")
                out.append((owner, int(arg)))
    return out


@fact(_each_file)
def events(file):
    """[(fn, level, message, fields)] of every tracing event: its format string, and the fields before it."""
    out = []
    for owner, body in _bodies(file):
        for k in range(len(body) - 4):
            if body[k] == ("id", "tracing") and body[k + 1] == ("op", "::") and body[k + 3] == ("op", "!"):
                args = _split(body[k + 5:_skip(body, k + 4) - 1])
                msgs = [n for n, a in enumerate(args) if len(a) == 1 and a[0][0] == "str"]
                if len(msgs) != 1:
                    raise ValueError(f"{file}: {owner}: an event with {len(msgs)} messages")
                out.append((owner, body[k + 2][1], args[msgs[0]][0][1][1:-1], [_text(a) for a in args[:msgs[0]]]))
    return out


# ── tests, benches and the text's identity ──────────────────────────────────────────────────────────────────────────

@fact()
def tests():
    """Every Rust test: (file, name), the unit tests by file, then the integration tests, in source order."""
    out = []
    for file in [f"src/{f}" for f in FILES] + sorted(str(p.relative_to(RUST)) for p in (RUST / "tests").glob("*.rs")):
        toks = _file_tokens(file)
        for k in range(len(toks) - 5):
            if [t for _, t in toks[k:k + 5]] == ["#", "[", "test", "]", "fn"]:
                out.append((file, toks[k + 5][1]))
    return out


@fact()
def test_names_used():
    """{file: {test: names}}: for every Rust test, the library's fn and type names its body mentions, sorted."""
    known = {i["name"] for f in FILES for i in _lib_items(f) if i["kind"] in ("fn", "struct", "enum")} - {"new", "default"}
    out = {}
    for file, test in tests.live():
        toks = _file_tokens(file)
        k = next(k for k in range(len(toks) - 1) if toks[k] == ("id", "fn") and toks[k + 1] == ("id", test))
        while toks[k] != ("op", "{"):
            k += 1
        body = toks[k:_skip(toks, k)]
        out.setdefault(file, {})[test] = sorted({t for kind, t in body if kind == "id" and t in known})
    return out


@fact()
def pinned_sse_rows():
    """The 32 SSE reference rows of sse.rs's tests, by test: the tuples of `let cases = [...]`, as floats and the kw.
    Constant mass: (Z, M, age in Myr, kw, Mc, L, R). Winds: (Z, M, age in Myr, kw, Mt, Mc, L, R)."""
    toks = _file_tokens("src/sse.rs")
    out = {}
    for test in ("evolve_matches_sse_reference", "evolve_with_winds_matches_sse_reference"):
        k = toks.index(("id", test))
        while toks[k:k + 3] != (("id", "cases"), ("op", "="), ("op", "[")):
            k += 1
        end = _skip(toks, k + 2)
        rows = []
        for part in _split(list(toks[k + 3:end - 1])):
            rows.append(tuple(_eval(tuple(cell), "sse.rs") for cell in _split(part[1:-1])))
        out[test] = rows
    return out


@fact()
def doc_tests():
    """Every fenced block in a doc comment: (file, line, fence info)."""
    out = []
    for f in FILES:
        fence = False
        for n, line in enumerate((SRC / f).read_text(encoding="utf-8").splitlines(), 1):
            m = re.match(r"\s*//[/!]\s*```(.*)$", line)
            if m:
                if not fence:
                    out.append((f"src/{f}", n, m.group(1).strip()))
                fence = not fence
        if fence:
            raise ValueError(f"{f}: an unterminated doc fence")
    return out


@fact()
def benches():
    """Every criterion bench name, in source order."""
    text = (RUST / "benches" / "benchmarks.rs").read_text(encoding="utf-8")
    return re.findall(r'bench_function\(\s*"([^"]+)"', text)


@fact()
def source_sha256():
    """sha256 of every Rust file of the spec: rust-old/ is frozen, and an edit to it fails --check."""
    paths = [p for d in ("src", "tests", "benches", "examples") for p in (RUST / d).rglob("*.rs")] + [RUST / "Cargo.toml"]
    return {str(p.relative_to(RUST)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(paths)}
