# 002 — The divergence register from Rust 1.1.0

**Status**: Accepted (rows are appended as the port finds them, never renumbered)
**Date**: 2026-12-18

## Context

The port carries every 1.1.0 function and feature (ADR 001), but Cyrius is not Rust, and accuracy rather than 1.1.0
decides values. Consumers moving from 1.x need one list of what differs.

## Decision

Every observable difference from 1.1.0 has a row here. An item of 1.1.0's public surface with neither a Cyrius
counterpart nor a row fails the surface gate. `docs/guides/migration-2.0.md` (M8) is written from this register.

| # | Rust 1.1.0 | Cyrius 2.0.0 | Compared by |
|---|---|---|---|
| 1 | methods, `new`, `Default`, builders | `tara_<type>_<method>(p, …)`, `tara_<type>_new(out, …)`, `tara_<type>_default(out)`; `StarBuilder`'s chained setters become setters on a builder record | per function |
| 2 | `Result<T, TaraError>`, `TaraError` | the function returns a `TARA_ERR_*` code, `TARA_ERR_NONE` on success, fills its result through an out-pointer, and takes an `err: *TaraError`, which may be 0, for the message; Display text byte for byte (D7) | code and text, class A |
| 3 | `From<std::io::Error> for TaraError` | not carried: tara does no I/O. The `IO` code stays, so 1.x error documents still read | — |
| 4 | `Option<T>` returns (`timescales`, `StellarType::from_kw`) and `StarBuilder`'s `Option` fields | a presence flag plus an out-pointer; −1 for "no subclass" | class A |
| 5 | `Vec` and `String` fields, `impl Into<String>` | owned record arrays and byte strings (`TaraBuf`) with fallible growth, `_drop` and `_clone`; a new record is initialised before use and dropped after it; an allocation failure returns `TARA_ERR_OUT_OF_MEMORY` where Rust aborts (D8) | element-wise; text as bytes, class A |
| 6 | `#[non_exhaustive]` enums | integer `TARA_*` members, append-only, with the `_ =>` arm | class A |
| 7 | tuple returns, e.g. `pp_branch_fractions` | Cyrius multi-value returns | per value |
| 8 | `logging::try_init` reading `RUST_LOG` | `tara_log_init` reading `TARA_LOG` (D9) | parsing rows, class A |
| 9 | the reserved Cargo features `optics`, `thermal`, `nuclear` | reserved names, not in `cyrius.cyml` yet: a Cyrius feature must select a dependency, so each enters with its bridge after the port is complete (D5) | — |
| 10 | glibc's `pow`, `exp`, `log`, `log10`, `expm1` | correctly rounded (ADR 003) | class F (1), listed |
| 11 | `powi`: compiler-builtins' square-and-multiply, more than one rounding for n ≥ 3 | correctly rounded xⁿ (ADR 003) | class F (1), listed |
| 12 | the expected values of the 32 pinned SSE test rows, from SSE on glibc's rounding | the oracle's values; 1.1.0's are measured (ADR 005) | class F (3) |
| 13 | `Debug` text on every type | not carried: JSON is the text form (D13) | — |
| 14 | building an error's message aborts the process when memory runs out | the code stands and the message is empty | `tests/foundation.tcyr` |

## Consequences

- **Positive** — a consumer reads one table to migrate.
- **Negative** — the register has to be kept current in every part; the surface gate enforces the API half of it.

## Alternatives considered

- **Record differences in the CHANGELOG only.** Rejected: a gate cannot read prose.
