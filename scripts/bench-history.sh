#!/usr/bin/env bash
# Records every Cyrius bench: one CSV row a bench, with the commit, the version and the host's load, which is what makes two
# rows comparable or not.
#
#   bash scripts/bench-history.sh                # appends to bench-history.csv
#   bash scripts/bench-history.sh other.csv
#
# Run it alone on the host. Rust 1.1.0's own record is rust-old/bench-history.csv; docs/benchmarks-rust-v-cyrius.md sets the
# two side by side. Figures are picoseconds a call, from lib/bench.cyr's line for each bench, and from its finer "per op in ps"
# line where it prints one (under 100 ns). A bench that is run and not recorded is an error.
set -euo pipefail
cd "$(dirname "$0")/.."
csv=${1:-bench-history.csv}
out=$(cyrius bench 2>&1) || { echo "$out" | tail -20; exit 1; }
row="$(date -u +%Y-%m-%dT%H:%M:%SZ),$(git rev-parse --short HEAD)$(git diff --quiet HEAD -- src tests || echo -dirty),$(tr -d '[:space:]' < VERSION),$(cut -d' ' -f1 /proc/loadavg)"
rows=$(echo "$out" | awk -v row="$row" '
    function ps(t,  v) { # a time with its unit, in picoseconds
        sub(/^[a-z(]*=/, "", t); gsub(/[),]/, "", t); v = t + 0
        return t ~ /ns$/ ? v * 1e3 : t ~ /us$/ ? v * 1e6 : t ~ /ms$/ ? v * 1e9 : t ~ /s$/ ? v * 1e12 : -1
    }
    function flush() { if (name != "") printf "%s,%s,%d,%d,%s\n", row, name, mean, least, n; name = "" }
    /^ +[^ ]+: [0-9.]+[a-z]+ avg \(/ {
        flush(); name = $1; sub(/:$/, "", name); mean = ps($2); least = ps($4); n = $(NF - 1); sub(/^\[/, "", n)
    }
    /per op in ps: mean/ { # its first two figures; the words come again in what it says of an unresolved least
        if (match($0, /mean [0-9]+ min [0-9]+/)) { split(substr($0, RSTART, RLENGTH), f, " "); mean = f[2]; least = f[4] }
    }
    END { flush() }')
ran=$(echo "$out" | grep -cE ' avg \(')
if [ "$ran" -eq 0 ] || [ "$(echo "$rows" | wc -l)" -ne "$ran" ] || echo "$rows" | grep -qE ',(-|0,)'; then
    echo "bench-history.sh: $ran benches ran, and these rows were read from them; nothing was recorded:"
    echo "$rows"
    exit 1
fi
[ -f "$csv" ] || echo "time,commit,version,load1,bench,mean_ps,min_ps,iterations" > "$csv"
echo "$rows" | tee -a "$csv"
