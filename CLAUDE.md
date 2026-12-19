# Tara — Claude Code Instructions

> **Core rule**: this file is **preferences, process, and procedures** — durable rules that change rarely. Volatile
> state (current version, port progress, test counts, consumers) lives in
> [`docs/development/state.md`](docs/development/state.md). Do not inline state here.

## Project Identity

**Tara** (Sanskrit: तारा — star) — Stellar astrophysics engine for the AGNOS science stack

- **Type**: Flat library (Cyrius), ported from the Rust crate 1.1.0; the port ships as 2.0.0
- **License**: GPL-3.0-only
- **Language**: Cyrius. The toolchain is pinned in `cyrius.cyml` `[package].cyrius`
- **Version**: `VERSION` at the project root is the source of truth. Don't inline the number here
- **Functional spec**: tara 1.1.0 (tag `1.1.0`), frozen at `rust-old/`. It says *what* to port. It is read as text:
  never compiled or run, never edited, never re-released. The maintainer deletes it after 2.0
- **Reference**: accuracy (ADR 001). Every golden value is the spec's formula, in the spec's operation order, evaluated
  in binary64 with correctly rounded primitives (MPFR). It is never any implementation's printed bits, and no Rust is
  run anywhere
- **SSE's third reference**: Hurley's Fortran, for science and never for bits (ADR 005). Measured, never gated
- **Precision**: f64 only (D1). The six soorat display fields stay f32 and are narrowed once
- **Plan of record**: [`docs/development/tara-port-plan.md`](docs/development/tara-port-plan.md), with the ADRs in
  [`docs/adr/`](docs/adr/)

## Consumers

AGNOS science stack, kiran, joshua, simulation apps. The current list and pins are in `state.md`.

**Depends on**: the Cyrius stdlib only. `optics` (prakash), `thermal` (ushma) and `nuclear` (kimiya) are reserved names;
their bridges are built after the port is complete (D5).

## Quick Start

```sh
cyrius deps                                   # resolve dependencies (vendors lib/)
cyrius build src/main.cyr build/tara          # compile
cyrius test                                   # run tests/*.tcyr
cyrius bench                                  # run benchmarks
bash scripts/gates.sh                         # every gate, on three targets: what CI runs
```

The reference tooling is `scripts/oracle/` (its [README](scripts/oracle/README.md) lists every command): Python 3 standard
library plus MPFR through ctypes, run with `python3 -I -B`; gfortran for the SSE cross-check alone. Write the golden corpus
before `cyrius test`:

```sh
python3 -I -B scripts/oracle/gen.py --write .
```

Generated files are never edited by hand: `src/constants.cyr`, `src/sse_data.cyr`, `tests/parity_const.cyr`,
`scripts/oracle/spec_facts.txt`, `scripts/oracle/digests.txt`, `docs/examples/*.expected`, `docs/development/rust-test-ledger.md` and `dist/`. Tools read the Rust spec only through
`rustsrc.py`'s recorded facts, never directly.

## Development Process

### P(-1): Scaffold Hardening (before any new features)

0. Read roadmap, the port plan, CHANGELOG, and open issues — know what was intended before auditing what was built
1. Test + benchmark sweep of existing code
2. Cleanliness check (below)
3. Get baseline benchmarks
4. Internal deep review — gaps, optimizations, security, logging/errors, docs
5. External research — domain completeness, missing capabilities, best practices, world-class accuracy
6. Cleanliness check — must be clean after review
7. Additional tests/benchmarks from findings
8. Post-review benchmarks — prove the wins
9. Repeat if heavy

### Cleanliness check

```sh
cyrius fmt --check <files>
cyrius lint <files>
cyrius vet src/main.cyr
cyrius doc --check <files>      # every public fn documented
cyrius build src/main.cyr build/tara
cyrius test                     # must be warning-free, not just passing
cyrius test --bounds
cyrius bench
cyrius deps --locked
cyrius audit                    # never pipe it: you would read the last command's exit status
```

`bash scripts/gates.sh` runs all of these and the rest: the reference checks, the ledgers, the probes and the suites on three
targets (x86_64 ELF, x86_64 PE under wine, aarch64 under qemu). CI runs the same script, and a part is done when it passes. It
verifies and never repairs, so first regenerate (`gen.py --write .`), rebundle (`cyrius distlib`) and rewrite the test ledger
(`rust_test_ledger.py .`). `cyrius lint` exits 0 with warnings, so read its output. Wine can lose output and still exit 0, so
read the summary lines, not only the status.

Every f64 type diagnostic is a warning, not an error, and each one is a bug.

### Work Loop / Working Loop (continuous)

1. Work phase — one module-sized part at a time, in the plan's milestone order (§7)
2. Cleanliness check
3. Test + benchmark additions: golden rows, trajectories (class T), the invariants (§6.2), JSON round trips, the Rust
   tests ported, bench twins
4. Run benchmarks, recorded against the Rust record (`docs/benchmarks-rust-v-cyrius.md`)
5. Internal review — performance, memory, security, throughput, correctness, and the surface against 1.1.0's
6. Cleanliness check — must be clean after review
7. Deeper tests/benchmarks from review observations
8. Run benchmarks again — prove the wins
9. If review heavy → return to step 5
10. Documentation — update CHANGELOG, `state.md`, roadmap, docs. A landed module joins `LANDED` in
    `scripts/oracle/milestones.py`, which makes its whole surface and every Rust test of it due
11. Version check — `VERSION`, `cyrius.cyml` (`${file:VERSION}`) and the zugot recipe all in sync
12. Return to step 1

### Task Sizing

- **Low/Medium effort**: Batch freely — multiple items per work loop cycle
- **Large effort**: Small bites only — break into sub-tasks, verify each before moving to the next. Never batch large items together
- **If unsure**: Treat it as large. Smaller bites are always safer than overcommitting
- Each verified milestone part ends with a summary and a request to commit before the next part starts

### Refactoring

- Refactor when the code tells you to — duplication, unclear boundaries, performance bottlenecks
- Never refactor speculatively. Wait for the third instance before extracting an abstraction
- Refactoring is part of the work loop, not a separate phase. If a review (step 5) reveals structural issues, refactor before moving to step 6
- Every refactor must pass the same cleanliness + benchmark gates as new code

## Key Principles

### Porting and reference

- **Everything ports.** Every Rust module, feature, test, benchmark and example gets a Cyrius counterpart or an ADR 002
  row. Nothing from 1.1.0's backlog folds into 2.0.0 (D14)
- **Where 1.1.0 is wrong, the port does it right**, and an ADR 002 row records the difference
- **The model comes first.** The Python model is transcribed from the Rust text *before* its Cyrius twin
- **Transcribe stateful and iterative code exactly**: same operation order, caps and termination tests. An algebraically
  equal rewrite is not a transcription. SSE keeps the Fortran's 1-based numbering (D11), as named fields: `t.tscls_1`
- **Never widen a parity class** to make a row pass
- **Constants and tables are generated**, never typed by hand
- Own the stack — tara IS the stellar astrophysics vocabulary

### Benchmarks and tests

- Never skip benchmarks. Speed is measured, not gated; a claim carries its numbers
- Every type has a JSON codec and a byte round-trip test
- Tests are named by topic, never by sequence. A test names the Rust tests it ports in its comment:
  `# rust src/star.rs: star_serde_roundtrip, sun_convenience`

### Cyrius forms of the Rust rules

- **Enums are append-only** `TARA_*` integers, never renumbered, matched with an `_ =>` arm (`#[non_exhaustive]`'s form)
- **`#must_use`** on all pure functions
- **No abort path in library code**: no `+?` / `-?` / `*?`, `assert_fatal`, `panic`, `unwrap` or `vec_push` in `src/`;
  errors carry a `TARA_ERR_*` code (D7)
- **Fallible functions** return a `TARA_ERR_*` code (`TARA_ERR_NONE` is 0), write results through out-pointers, and take
  `err: *TaraError`, which may be 0, for the message (ADR 002 row 2)
- **Owned memory is a `TaraBuf`** (`src/owned.cyr`): initialise a new record first (`tara_buf_init`, `tara_error_init`),
  because a struct local starts with whatever the stack held, and drop it after
- **Leak and overrun checks need `fl_poison_enable()`**: `fl_live_count()` is always 0 without it
- **Names** (D4): `tara_*` functions, `Tara*` structs, `_tara_*` private helpers, `TARA_*` constants
- No `src/` file includes another; the order is `[lib] modules` in `cyrius.cyml`
- Keep the dependency list lean: a stdlib leaf joins with its first caller

### f64 hygiene

- The **left** operand types the operator: write `2.0 * x`, never `2 * x`
- Bind every call result to a `: f64` local before using it in an operator or comparison
- Wherever Rust writes `-x`, write unary minus on a typed f64, never `0.0 - x`: the two differ in a zero's sign
- Never test an f64 for truth (`if (x)`): it tests bits, so −0.0 is true
- No exponent form in literals; write them positionally (D19). A hand-written module names its Rust files in a `# spec:`
  line, and `scripts/literals.py` holds its literals to them
- A raw address becomes a `*T` through a fn declared `: *T`; assigning it directly warns
- Transcendentals go through `src/mathx.cyr`'s `_tara_*` wrappers, never the builtins, and `max` / `min` / `clamp`
  through its typed ones (ADR 003)

## DO NOT

- **Do not commit or push** — the user handles all git operations; this includes `git add`, `git mv` and anything that stages
- **NEVER use `gh` CLI** — use `curl` to GitHub API only
- **Do not touch `rust-old/`** — it is frozen, read as text, and the maintainer's to delete
- **Do not add Rust to the tooling** — no cargo step, crate or binary in `scripts/` or the gates (ADR 001)
- **Do not commit `tests/golden/`** (generated; its digests are committed), `build/`, or Hurley's Fortran (ADR 005)
- Do not modify `lib/` (vendored by `cyrius deps`)
- Do not read, build or test prakash, ushma or kimiya before the port is complete (D5)
- Do not add unnecessary dependencies
- Do not break backward compatibility without a major version bump
- Do not skip benchmarks before claiming performance improvements
- **Do not update VERSION without explicit user permission** — it stays at 1.1.0 until M8

## Documentation Structure

```
Root files (required):
  README.md, CHANGELOG.md, CLAUDE.md, CONTRIBUTING.md, SECURITY.md, CODE_OF_CONDUCT.md, LICENSE

docs/:
  development/tara-port-plan.md — the port plan of record
  development/state.md — live state: each part's status and checks
  development/roadmap.md — completed, backlog, future
  development/port-parity.md — the probes' records and class F reports
  development/rust-test-ledger.md — generated: every Rust test, its milestone and what ports it
  benchmarks-rust-v-cyrius.md — the Rust record and the Cyrius twins
  architecture/overview.md — module map, data flow, consumers
  adr/NNN-title.md — architectural decision records
  guides/ — task-oriented how-tos
  examples/ — runnable Cyrius examples, each with its `.expected`, which `gen.py` writes
rust-old/ — the Rust 1.1.0 crate: the functional spec, read as text
```

## CHANGELOG Format

Follow [Keep a Changelog](https://keepachangelog.com/). Performance claims MUST include benchmark numbers. Breaking changes get a **Breaking** section with migration guide.
