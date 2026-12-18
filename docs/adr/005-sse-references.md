# 005 — SSE's references: the model, Hurley's Fortran, trajectories and the pinned rows

**Status**: Accepted (D3, D11). The commits are pinned, and P4 and P6 are recorded below.
**Date**: 2026-12-18

## Context

SSE is 74 % of the library, and 1.1.0's SSE code is a line-by-line port of Jarrod Hurley's Fortran (Hurley, Pols & Tout
2000, MNRAS 315, 543). 1.1.0 was checked against a Python transcription and a Fortran interpreter, neither of which was
committed. What survives is 32 pinned rows in `rust-old/src/sse.rs`'s tests.

## Decision

- **Two implementations must agree bit for bit**: the Python model (`scripts/oracle/model/`), transcribed from the Rust
  text before each Cyrius module, and the port.
- **With winds, parity is a trajectory (class T)**: every step's t, dt, M, M_c, L, R and stellar type, not only the end
  state. The step count and the radius-control iteration count are class A.
- **Hurley's Fortran is the scientific reference, never a source of golden rows.** It is compiled by gfortran at
  `-O0 -ffp-contract=off` and compared as class F: measured and reported.
  - The source is Hurley's package as AMUSE carries it (`amusecode/amuse`, `src/amuse_sse/src/`), fetched and hashed at a
    pinned commit and **never committed here**. It states no licence of its own, only a request to cite Hurley, Pols &
    Tout (2000).
  - COSMIC (MIT) is consulted at a pinned commit only for what 1.1.0 took from it above 100 M☉.
  - The commits are AMUSE `9f8c7af041b8272417e0fce2bf17e6398a7653d8` and COSMIC
    `c79a8458f964c897689ab6f6e1b047736a471727`, each file's sha256 in `scripts/oracle/fortran/fetch.py`.
- **The 32 pinned rows keep their inputs and stellar types; their expected M, M_c, L and R come from the oracle**, gated
  at 0 ulp. 1.1.0's values become a measurement (class F (3)). A tolerance is never widened to keep an old value.
- **The structure is 1.1.0's, with the Fortran's 1-based numbering**, so a line of the port can be read against both
  sources. The coefficient tables are generated from the spec, never typed.

## Consequences

- **Positive** — SSE is again checked against something other than itself, and every line can be traced to the Fortran.
- **Negative** — rebuilding the model is the largest piece of M0, and it shares a reading of the Rust text with the port.
  The Fortran and the pinned rows are the guard.
- **Neutral** — correct rounding may move some pinned rows past their 1.1.0 tolerance. P4 measures it before any Cyrius
  SSE code, and ADR 002 records any that move.

## What M0 measured (2026-12-18)

The full record is in [port-parity.md](../development/port-parity.md).

- **The model is the Fortran's equal.** On glibc's rounding it gives the same stellar type in all 2,160 grid rows, and with
  winds the same M, M_c, L and R to 1.7e-11. The constant-mass rows that differ by more than 1e-9 are 1.1.0's documented
  differences, each checked.
- **Correct rounding moves SSE very little** (P4): no stellar type changes, and no value moves by more than 5.7e-8. The 32
  pinned rows all stay within 1.1.0's tolerance of 1e-9, the worst at 6.5e-13, so they take the oracle's values with no
  row in ADR 002.
- **From 100 M☉ up, 1.1.0 is COSMIC's SSE, not Hurley's**: no mass caps, and without `star.f`'s rule that gives such a star
  no nuclear timescale past helium ignition. The port keeps 1.1.0's behaviour.

## Alternatives considered

- **Rebuild the Fortran interpreter.** Rejected: more work, and itself unverified.
- **No Fortran.** Rejected: only the 32 rows would then link the port to SSE.
- **Renumber the arrays from 0.** Rejected: every line would need an offset to check against either source.
