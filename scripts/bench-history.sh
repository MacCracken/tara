#!/usr/bin/env bash
# Records every Cyrius bench: one CSV row a bench, with the commit, the version and the host's load, which is what makes two
# rows comparable or not.
#
#   bash scripts/bench-history.sh                # appends to bench-history.csv
#   bash scripts/bench-history.sh other.csv
#
# Run it alone on the host. Rust 1.1.0's own record is rust-old/bench-history.csv; docs/benchmarks-rust-v-cyrius.md sets the
# two side by side. Figures are picoseconds a call, as lib/bench.cyr reports them, its clock's cost subtracted.
set -euo pipefail
cd "$(dirname "$0")/.."
csv=${1:-bench-history.csv}
[ -f "$csv" ] || echo "time,commit,version,load1,bench,mean_ps,min_ps,iterations" > "$csv"
out=$(cyrius bench 2>&1) || { echo "$out" | tail -20; exit 1; }
row="$(date -u +%Y-%m-%dT%H:%M:%SZ),$(git rev-parse --short HEAD)$(git diff --quiet HEAD -- src tests || echo -dirty),$(tr -d '[:space:]' < VERSION),$(cut -d' ' -f1 /proc/loadavg)"
echo "$out" | awk -v row="$row" '
    match($0, /^ +[A-Za-z0-9_\/.-]+: .* avg \(.*\[[0-9]+ iters\]/) { name = $1; sub(/:$/, "", name); n = $(NF - 1); sub(/^\[/, "", n) }
    /per op in ps: mean/ { for (i = 1; i < NF; i++) { if ($i == "mean") m = $(i + 1); if ($i == "min") l = $(i + 1) }
                           gsub(/[^0-9]/, "", m); gsub(/[^0-9]/, "", l)
                           print row "," name "," m "," l "," n; k++ }
    END { if (!k) { print "bench-history.sh: no bench line understood" > "/dev/stderr"; exit 1 } }' | tee -a "$csv"
