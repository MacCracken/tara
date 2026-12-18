#!/usr/bin/env bash
# Every Cyrius file formatted, lint-clean and documented, and the bundle lint-clean and vetted. One line a refusal.
#
# `cyrius lint` exits 0 with warnings, so its warning lines are read, not only its status. One file is let off a count:
# scripts/probes/p1_lang.cyr spells the smallest subnormal, the smallest normal and the largest finite f64 positionally, and
# those three lines are over 300 characters.
set -u
cd "$(dirname "$0")/.." || exit 2
fails=0
files=0
fail() { echo "FAIL $*"; fails=$((fails + 1)); }
lint() { # lint <file> <warnings allowed>
    local out rc n
    out=$(cyrius lint "$1" 2>&1)
    rc=$?
    n=$(echo "$out" | grep -cE '^ +warn |: warning')
    if [ "$rc" -ne 0 ] || [ "$n" -ne "$2" ]; then
        fail "lint $1 (exit $rc, $n warnings)"
        echo "$out" | grep -E '^ +warn |: warning|error' | head -5
    fi
}
while read -r f; do
    files=$((files + 1))
    cyrius fmt --check "$f" > /dev/null 2>&1 || fail "fmt $f"
    out=$(cyrius doc --check "$f" 2>&1)
    rc=$?
    if [ "$rc" -ne 0 ] || echo "$out" | grep -qE '[1-9][0-9]* undocumented'; then
        fail "doc $f (exit $rc: $(echo "$out" | tail -1))"
    fi
    allowed=0
    [ "$f" = scripts/probes/p1_lang.cyr ] && allowed=3
    lint "$f" "$allowed"
done < <(find src tests scripts/probes docs/examples -name '*.*cyr' -type f | LC_ALL=C sort)
[ "$files" -gt 0 ] || fail "no Cyrius file found"
lint dist/tara.cyr 0
cyrius vet dist/tara.cyr > /dev/null 2>&1 || fail "vet dist/tara.cyr"
echo "hygiene: $files files (fmt, lint, doc) and dist/tara.cyr (lint, vet): $fails failures"
[ "$fails" -eq 0 ]
