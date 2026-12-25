# 001 — Port to Cyrius as 2.0.0: Rust 1.1.0 is the functional spec, accuracy is the reference

**Status**: Accepted
**Date**: 2026-12-18 (the maintainer accepted the port plan's decisions D1–D19: "Accept all", with D5 changed)

## Context

AGNOS libraries are moving from Rust to Cyrius. tara 1.1.0, on crates.io since 2026-12-12, is the last Rust release. It
depends on no other AGNOS library, so nothing has to port before it.

Two questions decide how a port is proved: what it must do, and what value it must give. The first sibling ports ran the
frozen Rust crate as an oracle and later removed it. "What Rust printed" is not the right answer wherever glibc
misrounds, and the port exists to leave Rust.

## Decision

tara 2.0.0 is a Cyrius library, and **everything ports**. The plan of record is
[`tara-port-plan.md`](../development/tara-port-plan.md).

- **Rust 1.1.0 is the functional spec.** It moves to `rust-old/` as tagged and is read as text only: never compiled,
  run, linked or edited. The maintainer deletes it after 2.0.
- **Accuracy is the reference.** A golden value is the spec's formula, in the spec's operation order, evaluated in
  binary64 with correctly rounded primitives (MPFR). The maintainer: "Accuracy is the standard for the port, port
  transfer of rust is in functionalities and features if items need repair for oracle we will do it."
- **No Rust in the tooling, from day one.** Oracles, generators, ledgers and probes are Python (standard library plus
  MPFR through ctypes), with Fortran for the SSE cross-check (ADR 005).
- **The spec is frozen.** Where 1.1.0 is wrong, the port does it right and [ADR 002](002-port-api-divergences.md)
  records it.
- **Functional parity is gated without running Rust**: surface parity (every public item has a counterpart or an ADR 002
  row) and the test ledger (212 of 212 at M8).
- **Parity classes** (plan §6.1): A exact, B arithmetic (0 ulp), C transcendental (0 ulp against MPFR), D iterative (none
  planned), T trajectory, F functional (measured, not gated). A class is never widened to make a row pass.

The decisions, in short (the full text and what was not chosen are in plan §0.2):

| # | Decision |
|---|---|
| D1 | 2.0.0, f64 only, one tier; the six f32 soorat fields stay f32, narrowed once |
| D2 | The golden corpus is generated, never committed; its sha256 digests are |
| D3 | Two implementations (the Python model and the port), plus Hurley's Fortran, measured, for SSE (ADR 005) |
| D4 | `tara_*`, `Tara*`, `_tara_*`, `TARA_*` |
| D5 | One core bundle, `dist/tara.cyr`, soorat included; logging by `-D TARA_LOGGING`; `optics`, `thermal` and `nuclear` stay reserved and get bridges to prakash, ushma and kimiya only after the port is complete |
| D6 | Hand-written JSON codecs, byte-compatible with 1.x (ADR 004) |
| D7 | `TARA_ERR_*` codes with a `TaraError` record; Display text byte for byte |
| D8 | Owned record arrays and byte strings with fallible growth |
| D9 | sakshi and `log.cyr`, level-gated; `TARA_LOG` replaces `RUST_LOG` |
| D10 | ganita's correctly rounded tier; `powi` correctly rounded; Rust's NaN rules (ADR 003) |
| D11 | SSE keeps 1.1.0's structure and the Fortran's 1-based numbering; its tables are generated |
| D12 | The spec's facts are recorded at M0, so `rust-old/` can be deleted without breaking a script |
| D13 | `_eq`, struct copies and `_clone`; `Debug` is not carried |
| D14 | None of 1.1.0's backlog folds into 2.0.0 |
| D15 | Dependency order: foundation, closed forms, SSE in four steps, soorat, release |
| D16 | crates.io keeps `tara = "1"`; the zugot recipe moves to 1.1.0 now and to the bundle at 2.0.0 |
| D17 | The toolchain pin is 6.7.21 (6.7.24 since 2.2.0, 2026-12-24) |
| D18 | No start gate; M0 begins when the maintainer says so |
| D19 | Inline records for small fixed arrays, f64 blocks for the SSE arrays, positional literals checked against the spec, out-records past three return values |

## Consequences

- **Positive**
  - The project verifies itself with Cyrius, Python, MPFR and gfortran. No Rust toolchain is pinned.
  - The reference is the accurate value, the same on every target.
- **Negative**
  - The model and the port are two readings of one text, so a shared misreading could pass. The ported Rust tests, the
    Fortran comparison and the invariants (plan §6.2) are the guard.
  - Correctly rounded `pow` is much slower than glibc's, and SSE is `pow`-heavy. Measured, not gated.
  - tara is the first port on 6.7.21 and the first consumer of ganita's correctly rounded tier (probe P2).
- **Neutral**
  - kiran 1.0.0 stays on crates.io 1.x.

## Alternatives considered

- **A Rust oracle.** Rejected: it defines correct as what Rust printed.
- **6.7.18, with the sibling ports.** Rejected: tara would vendor the math and float printers that 6.7.21 ships.
- **Fold model improvements in.** Rejected: parity could no longer prove the port.
