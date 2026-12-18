"""Every relative link in the documentation names a file that exists.

    python3 -I -B scripts/doc_links.py .

Reads the Markdown files at the root and under docs/ and scripts/; links to other sites and to headings are not followed.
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
    print(f"doc links: {len(links)} relative links in {len(files)} files, {len(broken)} broken")
    return 1 if broken or not links else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
