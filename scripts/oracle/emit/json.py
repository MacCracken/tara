"""The golden module `json`: the text serde_json writes, and what it reads (D6, ADR 004). Class A, bytes and bits.

A document's row gives the value as the text 1.1.0 would write it back, or `E:Deserialize`. Where serde_json passes over
something the port refuses, the row holds the port's refusal and its note says what 1.x does. `StarBuilder` has the struct
forms at length (f64s, an enum, an `Option` of an enum and of a u8); every other type of a landed module has its own documents.
"""
import random

import golden as G
import milestones as MS
import mpfr_ref as M
import rustsrc as R
from model import jsonread as JR
from model import jsontext as J

F64_EDGES = [0.0, -0.0, 1.0, -1.0, 0.1, 5772.0, 1e15, 1e16, 1.5e16, 123456789012345680.0, 1e-5, 1e-6, 9.999e-6, 5e-324, -5e-324,
             2.2250738585072014e-308, 1.7976931348623157e308, float("nan"), float("inf"), float("-inf"), 2.0 ** 53, 0.1 + 0.2]
TEXTS = ["", "bad mass", 'quote " and \\ slash /', "\b\t\n\f\r", "\x00\x01\x1f\x7f", "तारा ★ 𝒯", "a" * 300, "\\u0041", "e\u0301"]
NUMBERS = """0 -0 0.0 -0.0 1 -1 10 1.0 1.5 0.1 -2.5e3 1e5 1E5 1e+5 1E-05 1e00005 0e5 0.000e-400 1e-400 -1e-400 5e-324 2e-324 3e-324
1.7976931348623157e308 1.7976931348623158e308 1.7976931348623159e308 1e308 1e309 -1e309 1e400 1e2147483647 1e2147483648
1e-2147483649 1e99999999999 0e99999999999 9007199254740993 9007199254740992.99999999999999999999 9223372036854775807
9223372036854775808 -9223372036854775808 -9223372036854775809 18446744073709551615 18446744073709551616 18446744073709550593
123456789012345678901234567890 0.30000000000000004 0.1000000000000000055511151231257827021181583404541015625
2.2250738585072011e-308 2.2250738585072014e-308 4.9406564584124654e-324 2.4703282292062328e-324 2.4703282292062327e-324
8.5 8.50 00 01 -01 1. .5 1.e5 1e 1e+ 1.5e- + +1 - -- -a 0x10 1_000 1,5 1f 1.5.5 1e5.5 NaN Infinity -Infinity inf nan null
true false "1" [1] {} {"a":1} 1a 1} 1] 1, 1:2""".split()
BLANKS = [b"", b" ", b" 1 ", b"\t1\n", b"\r\n1\r\n", b"\x0b1", b"\x0c1", b"1\x00", b"\xef\xbb\xbf1", b"\xc2\xa01", b"1 2", b"- 1", b"1 .5",
          b"1\xff", b"nul", b"nulll", b"/**/1", b"1//"]
BYTES = """0 1 9 10 99 100 255 256 -1 -0 0.0 1.0 1e2 2.55e2 007 00 "5" null true [5] 65536 9223372036854775807
18446744073709551615 18446744073709551616 -9223372036854775809 4294967296""".split()
STRINGS = [rb'""', rb'"abc"', rb' "a" ', rb'"\"\\\/\b\f\n\r\t"', rb'"\u0041\u00e9\u20AC\uFfFf"', rb'"\ud83d\ude00"', rb'"\uD83D\uDE00x"',
           rb'"\u0000"', rb'"\ud800"', rb'"\ud800x"', rb'"\ud800\n"', rb'"\ud800\u0041"', rb'"\ud800\ud800"', rb'"\udc00"', rb'"\udc00\ud800"',
           rb'"\u12"', rb'"\u123g"', rb'"\U0041"', rb'"\x41"', rb'"\a"', rb'"\0"', b'"\\', b'"', b'"abc', rb'"\"', b'"a\tb"', b'"a\nb"',
           b'"a\x00b"', b'"a\x1fb"', b'"a\x7fb"', '"तारा ★ 𝒯"'.encode(), b'"\xff"', b'"\xc3"', b'"\xc0\x80"', b'"\xed\xa0\x80"',
           b'"\xf4\x90\x80\x80"', b'"\xf0\x9f\x98"', b"'abc'", b"abc", b"null", b"1", b'["a"]', b'{"a":"b"}', b'"a" "b"', b'"a",']
# An f32's texts: what it keeps and loses, ties between two of them, integers past 2^53, and the ends of its range.
SINGLES = """0.1 16777217 16777217.0 16777219 9007199791611905 9007199791611905.0 9007199791611904 -9007199791611905 18446744073709551615
9223372586610589696 9223372586610589697 9223372586610589696.5 4611686293305294849 -4611686293305294849 -4611686293305294849.0 -9223372586610589697
1.00000005960464477539 1.00000005960464477540 3.4028235677973366e38
3.4028235677973365e38 1e39 -1e39 1e308 1e309 7e-46 7.1e-46 1e-400 -0 -0.0 1e5 "1" [1] null true""".split()
ERRORS = [b'{"MathError":"a"}', b' { "Io" : "a\\nb" } ', b'{"InvalidParameter":""}', b'{"Math\\u0045rror":"a"}', b'"MathError"', b'{}',
          b'{"MathError":null}', b'{"MathError":1}', b'{"MathError":["a"]}', b'{"MathError":"a","ModelError":"b"}',
          b'{"MathError":"a","MathError":"a"}', b'{"MathError":"a",}', b'{"MathError":"a"', b'{"mathError":"a"}', b'{"Math":"a"}',
          b'{"MathErrors":"a"}', b'{"":"a"}', b'{"MathError"}', b'{"MathError","a"}', b'{"MathError":"a"}}', b'["MathError","a"]',
          b'[]', b'null', b'1', b'{1:"a"}', b'{"MathError":"\\ud800"}', b'{"\\ud800":"a"}', b'{"MathError":"a\x01"}',
          b'{"MathError":"\xff"}', b'{"\xff":"a"}', b'', b'{"TaraError":{"MathError":"a"}}', b'{"MathError":{"MathError":"a"}}']

BUILDER = [1.0, 1.5, 5772.5, 2.25, 4.6e9, "G", 2, "V", 0.02]


def builder(**over):
    """A StarBuilder document, its parts by field name: a replaced text, or None to leave the field out."""
    out = []
    for (name, ty), v in zip(J.STRUCTS["StarBuilder"], BUILDER):
        part = over.get(name, J.text(ty, v)[0])
        if part is not None:
            out.append(f'"{name}":{part}')
    return out


def struct_docs():
    """Documents of every form serde_derive's visitor tells apart."""
    parts = builder()
    doc = lambda p: ("{" + ",".join(p) + "}").encode()
    row = [p.split(":", 1)[1] for p in parts]
    arr = lambda r: ("[" + ",".join(r) + "]").encode()
    ok = [doc(parts), doc(parts[::-1]), (" { " + " , ".join(p.replace(":", " : ", 1) for p in parts) + " } ").encode(), arr(row)]
    ok += [doc(builder(**{n: None})) for n, _ in J.STRUCTS["StarBuilder"]]                       # each field missing
    ok += [doc(builder(**{n: "null"})) for n, _ in J.STRUCTS["StarBuilder"]]
    ok += [doc(builder(spectral_class=t)) for t in ('"G"', '{"G":null}', ' { "W" : null } ', '{"G":0}', '{"G":null,"K":null}',
                                                    '{"G":null,"G":null}', '"g"', '"GV"', '""', '0', '["G"]', '{}', '{"Q":null}')]
    ok += [doc(builder(luminosity_class=t)) for t in ('"Ia"', '"VII"', '"IV"', '"VIII"', '"ia"', '5')]
    ok += [doc(builder(spectral_subclass=t)) for t in ("0", "9", "10", "255", "256", "-1", "2.0", '"2"', "-0")]
    ok += [doc(builder(mass_solar=t)) for t in ("1", "-0", "1e400", "1e-400", '"1"', "[1]", "true", "18446744073709551616")]
    ok += [doc(parts + [f'"mass_solar":{t}']) for t in ("1.0", "2.0")] + [doc(parts + ['"spectral_class":null'])]        # repeated
    for extra in ('"x":1', '"x":1,"x":2', '"x":{"mass_solar":3}', '"x":{"a":1,"a":2}', '"x":[1,[2,{"b":null}],"c",true,false]',
                  '"x":1e400', '"x":-1e999999999999', '"x":"\\ud800"', '"x":["\\udc00\\ud800"]', '"x":{"\\ud800":1}', '"\\ud800":1',
                  '"x":"\\u00"', '"x":"a\tb"', '"x":01', '"x":[1,]', '"x":', '"x"', 'x:1', '"":0', '"Mass_solar":9', '"mass_solar ":9',
                  '"mass\\u005fsolar":9', '"x":tru', '"x":nan', f'"x":{"[" * 127}{"]" * 127}', f'"x":{"[" * 128}{"]" * 128}',
                  f'"x":{"[" * 300}1{"]" * 300}', f'"x":{"[" * 128}{"]" * 127}', f'"x":{chr(123) + chr(34) + "a" + chr(34) + ":"}1'):
        ok += [doc(parts + [extra]), doc([extra] + parts)]
    ok += [arr(row[:n]) for n in (0, 1, 5, 8)] + [arr(row + ["null"]), arr(row + row), arr(row[:5] + ["null", "null"] + row[7:])]
    ok += [arr(row)[:-1] + b",]", arr(row)[:-1], doc(parts)[:-1], doc(parts)[:-1] + b",}", doc(parts) + b"1", b"{}", b"[]", b"null", b"1",
           b'"G"', b"", b"{", b"[", b"{,}", doc([p.replace(":", "=", 1) for p in parts]), doc(parts).replace(b",", b";", 1),
           doc(parts).replace(b'"mass_solar"', b"mass_solar"), b"[" + doc(parts) + b"]"]
    return ok


def types():
    """The serde types of the landed modules, but for the two that have rows of their own."""
    return [t[0] for f in R.FILES for t in (*R.structs(f), *R.enums(f))
            if "Serialize" in t[2] and MS.landed(f, t[0]) and t[0] not in ("StarBuilder", "TaraError")]


def type_docs(ty, rng):
    """Documents of a type: values written, then for a struct each field missing, `null` and twice, and the array form."""
    if ty in J.ENUMS:
        names = [v for v, _ in J.ENUMS[ty]]
        docs = [f'"{v}"' for v in names] + [f'{{"{v}":null}}' for v in names] + [f'"{names[0].lower()}"', f'"{names[-1]}x"', '""', "0", "null",
                                                                              f'["{names[0]}"]', f'{{"{names[0]}":0}}']
        return [d.encode() for d in docs], mutations([d.encode() for d in docs[:len(names)]], rng, 20)
    number = lambda: M.from_bits(rng.getrandbits(64)) if rng.random() < 0.2 else M.pow(10.0, rng.uniform(-12, 12))
    single = lambda: M.from_bits32(rng.getrandbits(32)) if rng.random() < 0.2 else M.f32(M.pow(10.0, rng.uniform(-8, 8)))
    docs, rows = [], []
    for _ in range(8):
        value = J.sample(ty, rng, number, single)
        rows.append([J.text(t, x)[0] for (_, t), x in zip(J.STRUCTS[ty], value)])
        docs.append(J.text(ty, value)[0])
    parts = [f'"{n}":{x}' for (n, _), x in zip(J.STRUCTS[ty], rows[0])]
    obj, arr = lambda p: "{" + ",".join(p) + "}", lambda p: "[" + ",".join(p) + "]"
    docs += [obj(parts[::-1]), obj(parts + ['"unknown":[1,{"a":null}]']), arr(rows[1]), arr(rows[1] + ["0"]), arr(rows[1][:-1]), arr([])]
    for k, (n, _) in enumerate(J.STRUCTS[ty]):
        docs += [obj(parts[:k] + parts[k + 1:]), obj(parts[:k] + [f'"{n}":null'] + parts[k + 1:]), obj(parts + [parts[k]]),
                 obj(parts[:k] + [f'"{n}":true'] + parts[k + 1:])]
    for k, (n, t) in enumerate(J.STRUCTS[ty]):                                   # arrays of every length, and of what they do not hold
        if t[0] == "[" or t.startswith("Vec<"):
            inner = t[4:-1] if t.startswith("Vec<") else t[1:].split(";")[0]
            one = J.text(inner, J.sample(inner, rng, number, single))[0]
            for x in ("[]", f"[{one}]", f"[{one},{one}]", f"[{one},{one},{one}]", f"[{one},{one},{one},{one}]", f"[{one},]", f"[{one},null]", "{}", "0",
                      f"[{one},[]]", f'[{one},"1"]', f"[[{one}]]"):
                docs.append(obj(parts[:k] + [f'"{n}":{x}'] + parts[k + 1:]))
            if inner[0] == "[":                                                  # and of their elements
                docs += [obj(parts[:k] + [f'"{n}":{x}'] + parts[k + 1:]) for x in
                         ("[[]]", "[[1,2]]", "[[1,2,3,4]]", "[[1,2,3],[1,2]]", "[[1,2,3],[1,2,3,4]]", "[1]", "[null]", "[{}]", "[[1,2,null]]")]
    for k, (n, t) in enumerate(J.STRUCTS[ty]):
        if t == "f32":
            docs += [obj(parts[:k] + [f'"{n}":{x}'] + parts[k + 1:]) for x in SINGLES]
        elif t == "String":
            docs += [obj(parts[:k] + [f'"{n}":{x}'] + parts[k + 1:]) for x in ('""', '"a\\n\\u0000\\ud83d\\ude00"', "null", "1", '"\\ud800"')]
    docs = [d.encode() for d in docs]
    return docs, mutations(docs[:8], rng, 60)


def mutations(docs, rng, n):
    """`n` documents, each one of `docs` with one to three bytes changed, dropped, doubled or inserted."""
    out = []
    for _ in range(n):
        d = bytearray(rng.choice(docs))
        for _ in range(rng.choice((1, 1, 1, 2, 3))):
            at = rng.randrange(len(d))
            what = rng.randrange(4)
            if what == 0:
                d[at] = rng.choice(b'{}[]:,"\\ntrue0123456789.eE+-_aGV \t\x1f\xc3')
            elif what == 1 and len(d) > 1:
                del d[at]
            elif what == 2:
                d.insert(at, d[at])
            else:
                d.insert(at, rng.choice(b'{}[]:,"\\0123456789.eE+- \n'))
        out.append(bytes(d))
    return out


def random_number(rng):
    """A number's text: any digits, point and exponent, with the short forms of doubles among them."""
    if rng.random() < 0.3:
        x = M.from_bits(rng.getrandbits(64))
        return G.serde_text(x)
    t = rng.choice(("", "-")) + str(rng.getrandbits(rng.choice((4, 20, 53, 54, 63, 64, 65, 120))))
    if rng.random() < 0.6:
        t += "." + "".join(rng.choice("0123456789") for _ in range(rng.choice((1, 3, 17, 40))))
    if rng.random() < 0.5:
        t += rng.choice("eE") + rng.choice(("", "+", "-")) + str(rng.choice((0, 1, 5, 22, 23, 290, 308, 320)))
    return t


def read_row(m, ty, doc):
    """One document of type `ty`, as the port answers it."""
    fn = f"serde_json::from_str<{ty}>"
    try:
        v, mapped = JR.read(ty, doc)
    except JR.Refused:
        m.row(fn, "A", [G.s(doc)], [G.err("Deserialize")])
        return
    if mapped:
        m.row(fn, "A", [G.s(doc)], [G.err("Deserialize")], "1.x reads it: " + ", ".join(sorted(mapped)))
        return
    m.row(fn, "A", [G.s(doc)], [G.f(v) if ty == "f64" else G.i(v) if ty == "u8" else G.s(v if ty == "String" else J.text(ty, v)[0])])


def emit():
    JR.self_checks()
    m = G.Module("json")
    rng = random.Random(4104)
    for x in F64_EDGES + [M.from_bits(rng.getrandbits(64)) for _ in range(300)]:
        m.row("serde_json::to_string<f64>", "A", [G.f(x)], [G.s(G.serde_text(x))])
    for n in (0, 1, 9, 10, 99, 100, 255):
        m.row("serde_json::to_string<u8>", "A", [G.i(n)], [G.s(str(n))])
    for t in TEXTS + [chr(c) for c in range(129)]:
        m.row("serde_json::to_string<String>", "A", [G.s(t)], [G.s(J.string(t))])
    for name, _ in J.ENUMS["TaraError"]:
        for t in TEXTS:
            m.row("serde_json::to_string<TaraError>", "A", [G.e("TaraError", name), G.s(t)], [G.s(J.text("TaraError", (name, t))[0])])
    for doc in [t.encode() for t in NUMBERS] + BLANKS + [random_number(rng).encode() for _ in range(600)]:
        read_row(m, "f64", doc)
    for doc in [t.encode() for t in BYTES]:
        read_row(m, "u8", doc)
    for doc in STRINGS:
        read_row(m, "String", doc)
    for doc in ERRORS + mutations(ERRORS[:4], rng, 250):
        read_row(m, "TaraError", doc)
    docs = struct_docs()
    for doc in docs + mutations(docs[:4], rng, 500):
        read_row(m, "StarBuilder", doc)
    for ty in types():
        for doc in sum(type_docs(ty, random.Random(ty)), []):
            read_row(m, ty, doc)
    return m
