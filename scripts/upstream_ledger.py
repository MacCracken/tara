"""The upstream ledger (port plan §10) against the code and the upstream repositories.

    python3 -I -B scripts/upstream_ledger.py [--check]
    python3 -I -B scripts/upstream_ledger.py --self-test

§10's table has one row a gap: | Ln | upstream | request | existing issue | stand-in | status |. A status begins with `open`,
`resolved` or `not filed`; a request already filed is written `I/<file>` or `P/<file>`, a file under
cyrius/docs/development/issues/ or proposals/ without its `.md`. The rules, the siblings' (mastishk 2.0.1's script):

1. every `UPSTREAM(Ln)` note in src/ names an open row, so no stand-in outlives its gap or goes unrecorded;
2. every open row names a request, and the request is still open there: one moved to `archived/` is resolved, and its row
   must say so. Without a ../cyrius checkout (CI) this is reported as unverified;
3. no row is listed twice, and every draft in docs/development/issues/ is named by a row.
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PLAN = ROOT / "docs" / "development" / "tara-port-plan.md"
DRAFTS = ROOT / "docs" / "development" / "issues"
UPSTREAM = ROOT.parent / "cyrius" / "docs" / "development"
NOTE = re.compile(r"UPSTREAM\((L\d+)\)")
REQUEST = re.compile(r"\b([IP])/(\d{4}-\d{2}-\d{2}-[a-z0-9-]+)")


def rows_of(plan):
    """({id: (status, requests, the row)}, problems)."""
    rows, problems = {}, []
    section = plan[plan.index("## 10. "):plan.index("## 11. ")]
    for line in section.splitlines():
        m = re.match(r"\| (L\d+) \|", line)
        if not m:
            continue
        cells = [c.strip() for c in line.strip("|").split("|")]
        status = next((s for s in ("open", "resolved", "not filed") if cells[-1].startswith(s)), None)
        if m[1] in rows:
            problems.append(f"{m[1]} is listed twice")
        if status is None or len(cells) != 6:
            problems.append(f"{m[1]}: its status is none of open, resolved, not filed, or it has not six columns")
        rows[m[1]] = (status, REQUEST.findall(cells[3]), line)
    return rows, problems


def check(plan, src, drafts, exists):
    """The problems of a plan's text, {src file: text}, the drafts' names, and `exists(kind, name)`: "open", "archived",
    "missing" or None where there is no checkout."""
    rows, problems = rows_of(plan)
    for path, text in sorted(src.items()):
        for n, line in enumerate(text.splitlines(), 1):
            problems += [f"{path}:{n}: UPSTREAM({r}) names no open row" for r in NOTE.findall(line)
                         if rows.get(r, (None,))[0] != "open"]
    unverified = 0
    for rid, (status, requests, _) in rows.items():
        if status == "open" and not requests:
            problems.append(f"{rid} is open and names no request")
        for kind, name in requests if status == "open" else ():
            where = exists(kind, name)
            unverified += where is None
            if where == "archived":
                problems.append(f"{rid}: {name} is archived upstream: resolved, so the row and its stand-in are due a look")
            elif where == "missing":
                problems.append(f"{rid}: no {name} upstream")
    problems += [f"docs/development/issues/{d}: a draft no row names" for d in drafts if d not in plan]
    return rows, problems, unverified


def upstream(kind, name):
    if not UPSTREAM.is_dir():
        return None
    d = UPSTREAM / {"I": "issues", "P": "proposals"}[kind]
    return "open" if (d / f"{name}.md").exists() else "archived" if (d / "archived" / f"{name}.md").exists() else "missing"


def self_test():
    def plan(*rows): return "## 10. Ledger\n" + "\n".join(rows) + "\n## 11. Risks\n"
    a = "| L1 | cyrius | an ask | I/2026-01-01-an-issue | a stand-in | open |"
    b = "| L2 | cyrius | another | none | none | not filed: no need |"
    here = lambda k, n: "open"                                                      # noqa: E731
    cases = [((plan(a, b), {"src/x.cyr": "# UPSTREAM(L1)"}, [], here), 0),
             ((plan(a, b), {"src/x.cyr": "# UPSTREAM(L2)"}, [], here), 1),           # a note on a row that is not open
             ((plan(a, b), {"src/x.cyr": "# UPSTREAM(L9)"}, [], here), 1),
             ((plan(a, a), {}, [], here), 1), ((plan(a.replace("| open |", "| maybe |")), {}, [], here), 1),
             ((plan(a.replace("I/2026-01-01-an-issue", "none")), {}, [], here), 1),
             ((plan(a), {}, [], lambda k, n: "archived"), 1), ((plan(a), {}, [], lambda k, n: "missing"), 1),
             ((plan(a), {}, [], lambda k, n: None), 0), ((plan(a), {}, ["2026-02-02-draft.md"], here), 1)]
    for k, (args, want) in enumerate(cases):
        got = check(*args)[1]
        assert len(got) == want, (k, got)
    print(f"upstream_ledger --self-test: ok ({len(cases)} cases)")
    return 0


def main(argv):
    if argv[1:] == ["--self-test"]:
        return self_test()
    src = {str(p.relative_to(ROOT)): p.read_text(encoding="utf-8") for p in (ROOT / "src").rglob("*.cyr")}
    drafts = [p.name for p in sorted(DRAFTS.glob("*.md"))] if DRAFTS.is_dir() else []
    rows, problems, unverified = check(PLAN.read_text(encoding="utf-8"), src, drafts, upstream)
    for rid, (status, requests, _) in rows.items():
        notes = sum(len(re.findall(rf"UPSTREAM\({rid}\)", t)) for t in src.values())
        print(f"  {rid} {status}: {', '.join(n for _, n in requests) or 'no request'}; {notes} notes in src/")
    for p in problems:
        print("  PROBLEM: " + p)
    print(f"upstream ledger: {len(rows)} rows, {len(drafts)} drafts, {len(problems)} problems"
          + (f"; {unverified} requests unverified (no ../cyrius checkout)" if unverified else ""))
    return 1 if problems and argv[1:] == ["--check"] else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
