#!/usr/bin/env bash
# tara — the full gate run (port plan §7): the lock, the reference, the build and bundle, the suites on three targets, the
# probes, hygiene, the ledgers, then benches, fuzzing and the audit. CI runs this script whole.
#
#   bash scripts/gates.sh                                                          # everything; logs in build/gates/
#   mkdir -p build/gates && bash scripts/gates.sh > build/gates/gates.log 2>&1     # the whole run in one file
#
# Rules (CLAUDE.md, port plan §7), the sibling ports' (mastishk 2.0.1's and bhava 3.1.3's gates.sh):
# - the lock is checked first: a build re-vendors lib/, so a later check would pass a lib/ a build had already repaired;
# - the gate verifies and never repairs: a stale generated file or bundle fails, and stays as it was;
# - cyrius steps run one at a time (builds share lib/ and build/), so wine and qemu never run together;
# - the read-only Python checks, and the Fortran comparison, run beside them, and every one is joined before anything that
#   benchmarks. A step's order in the log is not its order in time;
# - a wine run can lose its output and still exit 0, so each target's test log must equal ELF's, and every warning counts;
# - a step whose tooling or host program is missing is SKIPped by name, never passed silently;
# - everything is written under build/; nothing is staged; no Rust is compiled or run.
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT" || exit 2
[ $# -eq 0 ] || { echo "usage: bash scripts/gates.sh"; exit 2; }
OUT=$ROOT/build/gates
mkdir -p "$OUT"
rm -rf "$OUT/steps"
mkdir -p "$OUT/steps"
export WINEDEBUG=-all
for v in $(compgen -e); do # the gate builds what the manifest says
    case $v in CYRIUS_HOME) ;; CYRIUS_*) unset "$v" ;; esac
done
ulimit -c 0 # a crash under qemu would leave a core of about 270 MB
PY="python3 -I -B"
KNOWN="warning:lib/hisab\.cyr:[0-9:]+ duplicate fn '(f64_fmod|f64_copysign)'" # the two names the stdlib took up after hisab's pin (ADR 006)

FAILED=()
SKIPPED=()
TIMES=()
T0=$(date +%s)
fail() { # fail <what> [its log]
    FAILED+=("$1")
    echo "--- FAILED: $1"
    if [ -n "${2:-}" ] && [ -s "$2" ]; then tail -15 "$2" | sed 's/^/    | /'; fi
}
skip() { SKIPPED+=("$1"); echo "=== SKIP: $1"; }
took() { awk -v a="$1" -v b="$2" 'BEGIN { printf "%.1f", b - a }'; }
warnings() { grep -i 'warning' "$1" | grep -vE "$KNOWN" | wc -l; }

report() { # report <name> <want rc> <pattern that must appear> : the step's verdict, from its log, status and times
    local log=$OUT/steps/$1.out rc start end
    read -r rc start end < "$OUT/steps/$1.rc"
    echo "=== $1"
    grep -E "$3" "$log" | tail -3
    echo "--- exit $rc ($(took "$start" "$end") s)"
    TIMES+=("$(printf '%7.1f' "$(took "$start" "$end")") s  $1")
    if [ "$rc" -ne "$2" ]; then
        fail "$1 (exit $rc, want $2)" "$log"
    elif ! grep -qE "$3" "$log"; then
        fail "$1 (no verdict: nothing matches /$3/)" "$log"
    elif grep -q 'Traceback (most recent call last)' "$log" && [ "$2" -eq 0 ]; then
        fail "$1 (a Python traceback)" "$log"
    fi
}
do_step() { # do_step <name> <cmd...> : run it, keeping its log, status and times
    local name=$1 start rc
    shift
    start=$(date +%s.%N)
    "$@" > "$OUT/steps/$name.out" 2>&1
    rc=$?
    echo "$rc $start $(date +%s.%N)" > "$OUT/steps/$name.rc"
}
run() { # [WANT=rc] run <name> <pattern> <cmd...>
    local name=$1 pat=$2
    shift 2
    do_step "$name" "$@"
    report "$name" "${WANT:-0}" "$pat"
}
BG=()
beside() { # beside <name> <pattern> <cmd...> : a read-only step that runs beside the chain; `join` reports it
    local name=$1
    BG+=("$name|$2")
    shift 2
    do_step "$name" "$@" &
}
join() {
    local b
    wait
    for b in "${BG[@]}"; do report "${b%%|*}" 0 "${b#*|}"; done
    BG=()
}
lib_digest() { { find lib -type f | LC_ALL=C sort; echo cyrius.lock; } | xargs sha256sum | sha256sum; }

echo "=== tara gates at $(git rev-parse --short HEAD 2> /dev/null): $(cyrius version 2>&1 | head -1), $(python3 --version)"
for tool in qemu-aarch64 wine; do
    command -v "$tool" > /dev/null || { echo "gates.sh: $tool is required (the suites run on three targets)"; exit 2; }
done

# ── 0. The lock ─────────────────────────────────────────────────────────────────────────────────────────────────────
LIB0=$(lib_digest)
run deps-locked '.' cyrius deps --locked
# The bridges' libraries too (ADR 006): every feature of the manifest at once.
FEATURES=$(awk '/^\[/ { on = ($0 == "[features]"); next } on && /^[a-z_]+ *=/ && $1 != "default" { printf "%s%s", sep, $1; sep = "," }' cyrius.cyml)
run deps-locked-features '.' cyrius deps --locked --features "$FEATURES"
# --locked passes a lock that still has the commit of a tag the manifest has left, with only a note.
if grep -E 'cyrius.lock keeps .* pin' "$OUT/steps/deps-locked-features.out"; then fail "deps-locked-features (a stale pin: delete cyrius.lock and resolve again)"; fi
if [ "${#FAILED[@]}" -gt 0 ]; then
    echo "=== stopped: lib/ or cyrius.lock is not what the pin resolves, and a build would write over it"
    exit 1
fi

# ── 1. The reference ────────────────────────────────────────────────────────────────────────────────────────────────
run gen-committed '^gen --committed: .* 0 not current$' $PY scripts/oracle/gen.py --committed .
if [ "${#FAILED[@]}" -gt 0 ]; then
    echo "=== stopped: a committed generated file is stale, and writing the corpus would repair it"
    exit 1
fi
run gen-write '^gen --write: ' $PY scripts/oracle/gen.py --write .
beside gen-check '^gen --check: .* 0 not current$' $PY scripts/oracle/gen.py --check .
beside gen-digests 'every digest as recorded$' $PY scripts/oracle/gen.py --digests .
beside mpfr-ref '^mpfr_ref --check: .* 0 failed' $PY scripts/oracle/mpfr_ref.py --check .
beside spec-facts '^spec_facts' $PY scripts/oracle/spec_facts.py --check .
beside model-check '^model_check: .* 0 problems$' $PY scripts/oracle/model_check.py
beside literals-self-test 'cases pass$' $PY scripts/literals.py --self-test
beside literals '^literals --check: .* 0 problems$' $PY scripts/literals.py --check .
beside surface-self-test 'ok \(' $PY scripts/surface_parity.py --self-test
beside surface-parity '^surface parity: .* 0 problems$' $PY scripts/surface_parity.py .
beside test-ledger-self-test 'ok \(' $PY scripts/rust_test_ledger.py --self-test
beside test-ledger '^rust test ledger: .* 0 problems$' $PY scripts/rust_test_ledger.py . --complete
beside upstream-self-test 'ok \(' $PY scripts/upstream_ledger.py --self-test
beside upstream-ledger '^upstream ledger: .* 0 problems' $PY scripts/upstream_ledger.py --check
beside doc-links '^doc links: .* 0 broken, [1-9][0-9]* names, 0 unknown$' $PY scripts/doc_links.py .
# Hurley's Fortran is measured, not gated, but for the stellar types (ADR 005). It needs gfortran and its sources, which
# fetch.py downloads once at pinned hashes, so it runs where both are.
if ! command -v gfortran > /dev/null; then
    skip "sse_ref.py, SSE against Hurley's Fortran (no gfortran on this host)"
elif ! $PY scripts/oracle/fortran/fetch.py > "$OUT/steps/fetch.out" 2>&1; then
    skip "sse_ref.py, SSE against Hurley's Fortran (its sources are not here: $(tail -1 "$OUT/steps/fetch.out"))"
else
    beside sse-ref 'no type disagreement$' $PY scripts/oracle/sse_ref.py --jobs 3
fi

# ── 2. The build and the bundle ─────────────────────────────────────────────────────────────────────────────────────
run build '^OK|OK \(' cyrius build src/main.cyr build/tara
run scaffold-runs '^tara ready$' ./build/tara
run distlib-check 'current: dist/tara.cyr' cyrius distlib --check
for b in dist/*.cyr; do # a bridge's bundle has names that only the core and its library define, which --check says and allows
    grep -q "current: $b\$" "$OUT/steps/distlib-check.out" || fail "distlib-check ($b is not current)" "$OUT/steps/distlib-check.out"
done
# The bundle as a consumer takes it: included alone, built without a warning, and run on each target; then with events,
# taking its level from the environment.
cat > "$OUT/consumer.cyr" <<'C'
include "dist/tara.cyr"

alloc_init();
var gm: f64 = TARA_GM_SUN;
fmt_hex(load64(&gm));
println(" tara bundle ready");
#ifdef TARA_LOGGING
print_num(tara_log_init());
println(" is the log level");
#endif
sys_exit_group(0);
C
for t in elf aarch64 pe; do
    case $t in
        elf) flag=() how=() ;;
        aarch64) flag=(--aarch64) how=(qemu-aarch64) ;;
        pe) flag=(--win) how=(wine) ;;
    esac
    run "consumer-$t-build" 'OK \(' cyrius build "${flag[@]}" build/gates/consumer.cyr "build/gates/consumer-$t"
    n=$(warnings "$OUT/steps/consumer-$t-build.out")
    [ "$n" -eq 0 ] || fail "consumer-$t-build ($n warnings)"
    run "consumer-$t" '^441cc70534284d5e tara bundle ready' "${how[@]}" "build/gates/consumer-$t"
    run "consumer-$t-logging-build" 'OK \(' cyrius build "${flag[@]}" -D TARA_LOGGING build/gates/consumer.cyr "build/gates/consumer-$t-logging"
    n=$(warnings "$OUT/steps/consumer-$t-logging-build.out")
    [ "$n" -eq 0 ] || fail "consumer-$t-logging-build ($n warnings)"
    run "consumer-$t-logging" '^3 is the log level' env TARA_LOG=off,tara=info "${how[@]}" "build/gates/consumer-$t-logging"
done
n=$(warnings "$OUT/steps/build.out")
[ "$n" -eq 0 ] || fail "build ($n warnings)"
# The examples, on the bundles as a consumer builds them: no warning, and on each target the output the model gives.
for e in star_basics spectral_analysis nucleosynthesis starlight hydrogen_lines supernova; do
    for t in elf aarch64 pe; do
        case $t in
            elf) flag=() how=() ;;
            aarch64) flag=(--aarch64) how=(qemu-aarch64) ;;
            pe) flag=(--win) how=(wine) ;;
        esac
        run "example-$e-$t-build" 'OK \(' cyrius build "${flag[@]}" "docs/examples/$e.cyr" "build/gates/$e-$t"
        n=$(warnings "$OUT/steps/example-$e-$t-build.out")
        [ "$n" -eq 0 ] || fail "example-$e-$t-build ($n warnings)"
        run "example-$e-$t" '.' "${how[@]}" "build/gates/$e-$t"
        if ! diff <(tr -d '\r' < "$OUT/steps/example-$e-$t.out") "docs/examples/$e.expected" > "$OUT/steps/example-$e-$t.diff"; then
            fail "example-$e-$t (its output is not docs/examples/$e.expected)" "$OUT/steps/example-$e-$t.diff"
        fi
    done
done

# ── 3. The suites: ELF, ELF --bounds, aarch64 (qemu), PE (wine) ─────────────────────────────────────────────────────
suites=$(find tests -name '*.tcyr' | wc -l)
told() { tr -d '\r' < "$1" | grep -vE '^note:|^warning:lib/|^ +note:'; } # a log less the compiler's own notes
replays=$(grep -l '_par_summary();' tests/*.tcyr | wc -l) # the suites that replay golden rows; each prints a summary
clean_summaries() { [ "$(tr -d '\r' < "$1" | grep -cE '^parity summary: [1-9][0-9]* rows, [1-9][0-9]* ok, 0 failing$')" -eq "$replays" ]; }
for t in elf bounds aarch64 win; do
    [ $t = elf ] && flag=() || flag=("--$t")
    run "test-$t" "^$suites passed, 0 failed\$" cyrius test "${flag[@]}"
    log=$OUT/steps/test-$t.out
    n=$(warnings "$log")
    [ "$n" -eq 0 ] || fail "test-$t ($n warnings)" "$log"
    grep 'parity summary' "$log"
    clean_summaries "$log" || fail "test-$t (a golden suite has no clean summary)"
    if [ $t != elf ] && ! diff <(told "$OUT/steps/test-elf.out") <(told "$log") > "$OUT/steps/test-$t.diff"; then
        fail "test-$t (its output differs from ELF's)" "$OUT/steps/test-$t.diff"
    fi
done

# The suites again with tara's log events compiled in: every event is built, and nothing else changes.
run test-logging "^$suites passed, 0 failed\$" cyrius test -D TARA_LOGGING
log=$OUT/steps/test-logging.out
n=$(warnings "$log")
[ "$n" -eq 0 ] || fail "test-logging ($n warnings)" "$log"
clean_summaries "$log" || fail "test-logging (a golden suite has no clean summary)"

# ── 4. The probes and the correctly rounded tier, on the three targets ──────────────────────────────────────────────
run probes '^probes: all pass$' bash scripts/probes/run.sh
run cr-verify 'every result correctly rounded, identical on every target$' $PY scripts/oracle/cr_verify.py --quick
WANT=1 run cr-verify-tampered '; FAILED$' $PY scripts/oracle/cr_verify.py --quick --only ln --tamper ln --targets elf
run hygiene '^hygiene: .* 0 failures$' bash scripts/hygiene.sh
join

# ── 5. Alone: benches, fuzzing, coverage, the audit ─────────────────────────────────────────────────────────────────
run bench '^=== [1-9][0-9]* passed, 0 failed ===$' cyrius bench
run fuzz '^=== [1-9][0-9]* passed, 0 failed ===$' cyrius fuzz --poison=ab --bounds
for s in bench fuzz; do
    n=$(warnings "$OUT/steps/$s.out")
    [ "$n" -eq 0 ] || fail "$s ($n warnings)"
done
if grep -qE '^(public |pub )?fn tara_' src/*.cyr; then
    run coverage 'Functions executed' cyrius coverage --exec --min 80
else
    skip "cyrius coverage --exec --min 80 (no public fn in src/ until M1)"
fi
run audit 'ok: lint clean' cyrius audit

# ── 6. What the run must not have changed ───────────────────────────────────────────────────────────────────────────
[ "$LIB0" = "$(lib_digest)" ] || fail "lib/ or cyrius.lock changed during the run"
[ -z "$(git diff --cached --name-only 2> /dev/null)" ] || fail "files are staged (the maintainer does all git)"

echo "=== step times"
printf '%s\n' "${TIMES[@]}" | sort -rn | head -12
echo "=== total $(($(date +%s) - T0)) s, ${#TIMES[@]} steps"
[ "${#SKIPPED[@]}" -eq 0 ] || printf '=== SKIPPED: %s\n' "${SKIPPED[@]}"
if [ "${#FAILED[@]}" -gt 0 ]; then
    printf '=== FAILED: %s\n' "${FAILED[@]}"
    exit 1
fi
echo "=== every gate passed"
