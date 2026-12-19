"""Every relative link in the documentation names a file that exists, and every name of tara's that a reader is told to use is
one the bundle has.

    python3 -I -B scripts/doc_links.py .

Reads the Markdown files at the root and under docs/ and scripts/; links to other sites and to headings are not followed. The
names are those in the README and the guides, read against the bundles in dist/.
"""
import re
import sys
from pathlib import Path


def main(argv):
    root = Path(argv[1] if len(argv) > 1 else ".")
    files = [*root.glob("*.md"), *(root / "docs").rglob("*.md"), *(root / "scripts").rglob("*.md")]
    links = [(f, m) for f in sorted(files) for m in re.findall(r"\]\(([^)#\s]+)(?:#[^)]*)?\)", f.read_text(encoding="utf-8"))
             if not re.match(r"[a-z]+:", m)]
    broken = [(f, m) for f, m in links if not (f.parent / m).exists()]
    for f, m in broken:
        print(f"  {f}: {m}")
    # TARA_LOG is a variable of the environment, TARA_LOGGING a flag of the build; `tara_*` and the like are patterns.
    has = set(re.findall(r"\w+", "\n".join(b.read_text(encoding="utf-8") for b in (root / "dist").glob("*.cyr")))) | {"TARA_LOG", "TARA_LOGGING"}
    used = {(f, n) for f in (root / "README.md", *sorted((root / "docs" / "guides").glob("*.md")))
            for n in re.findall(r"\b(?:tara_|Tara(?=[A-Z])|TARA_)\w+(?![\w*])", f.read_text(encoding="utf-8"))}
    unknown = sorted((str(f), n) for f, n in used if n not in has)
    for f, n in unknown:
        print(f"  {f}: {n} is no name in dist/")
    print(f"doc links: {len(links)} relative links in {len(files)} files, {len(broken)} broken, {len({n for _, n in used})} names, "
          f"{len(unknown)} unknown")
    return 1 if broken or unknown or not links or not used else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
