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
| 4 | `Option<T>` returns (`timescales`, `StellarType::from_kw`) and `StarBuilder`'s `Option` fields | a presence flag plus an out-pointer; in `TaraStarBuilder` and `tara_star_new`, a class or subclass of −1 is none, to be derived | class A |
| 5 | `Vec` and `String` fields, `impl Into<String>` | owned record arrays and byte strings (`TaraBuf`) with fallible growth, `_drop` and `_clone`; a text goes in as its bytes and their count. `_init`, `_new`, `_default` and `_clone` make a new record, every other function replaces what such a record holds or leaves it as it was, and `_drop` frees it; an allocation failure returns `TARA_ERR_OUT_OF_MEMORY` where Rust aborts (D8) | element-wise; text as bytes, class A |
| 6 | `#[non_exhaustive]` enums | integer `TARA_*` members, append-only, with the `_ =>` arm | class A |
| 7 | tuple returns, e.g. `pp_branch_fractions` | Cyrius multi-value returns | per value |
| 8 | `logging::try_init` and `try_init_dev` reading `RUST_LOG`; an error when a subscriber is already set | `tara_log_init` and `tara_log_init_dev` reading `TARA_LOG` (D9), and returning the level in force, 0 (off) to 5 (trace): the first call decides and a later one changes nothing. The level is one for the whole library, and sakshi's, so the process's. A list holds levels and `tara[=<level>]`; a directive for one module, a span or another library is refused with a warning, and the default applies | parsing rows, class A |
| 9 | the reserved Cargo features `optics`, `thermal`, `nuclear` | reserved names, not in 2.0's `cyrius.cyml`: a Cyrius feature must select a dependency, so each enters with its bridge after the port is complete (D5). All three have, in 2.1.0 (ADRs 007, 008, 009) | `tests/optics.tcyr`, `tests/thermal.tcyr`, `tests/nuclear.tcyr` |
| 10 | glibc's `pow`, `exp`, `log`, `log10`, `expm1` | correctly rounded (ADR 003) | class F (1), listed |
| 11 | `powi`: compiler-builtins' square-and-multiply, more than one rounding for n ≥ 3 | correctly rounded xⁿ (ADR 003) | class F (1), listed |
| 12 | the expected values of the 32 pinned SSE test rows, from SSE on glibc's rounding | the oracle's values; 1.1.0's are measured (ADR 005) | class F (3) |
| 13 | `Debug` text on every type | not carried: JSON is the text form (D13) | — |
| 14 | building an error's message aborts the process when memory runs out | the code stands and the message is empty | `tests/foundation.tcyr` |
| 15 | a float read from JSON can be off in the last place: serde_json was built without `float_roundtrip`. It misreads 1 in 9 of the values it writes itself between 1e-3 and 1e10 (2,178 of 20,000), by 1 ulp | correctly rounded, so every value written reads back to the bit | class A |
| 16 | in a JSON member the type does not have, serde_json passes over a lone surrogate escape and nesting of any depth | such a document is refused when a string in it holds a lone surrogate escape, or past 128 open containers (bayan's limits) | 10 golden rows, class A |
| 17 | `TaraError`'s JSON has five variants | the port's own codes are written and read in the same form, `{"OutOfMemory":""}`; 1.x refuses those | `tests/foundation.tcyr` |
| 18 | `tracing` events, through whatever subscriber is set; `try_init_dev` adds the file and line | the same 16 events at the same levels, compiled in only with `-D TARA_LOGGING` and sent to sakshi as `<target>: <message> <key>=<value> …`, floats as `{}` writes them; sakshi's line format, with no file or line | each event's level, target and message by `surface_parity.py` |
| 19 | an enum value is always one of its variants | enums are integers, so a number that is no variant can be passed: building, writing JSON, formatting and evolving a star with such an option refuse it with `TARA_ERR_INVALID_PARAMETER`, a function that answers with a number gives a NaN, and a stellar type that is none has the phase and the `kw` −1 | `tests/star.tcyr`, `tests/atmosphere.tcyr`, `tests/sse_evolve.tcyr` |
| 20 | `evolve_helium_star_with` without winds, for a helium star lighter than the core that lights helium in a star of M_HeF (0.318 M☉ at Z = 0.02): a helium white dwarf, as documented, but only until the helium main sequence it never had would have ended. Then it is a helium giant or a young carbon-oxygen white dwarf: at 0.3 M☉ and 1.42 Gyr its luminosity jumps from 7.0 × 10⁻⁴ to 0.44 L☉ | a helium white dwarf for good, as in SSE and in 1.1.0's own integration with winds | golden rows; `tests/sse_evolve.tcyr` |
| 21 | `SseModel::evolve_track` returns a `Vec<StellarState>` | `tara_sse_model_evolve_track` fills a `TaraBuf` with one `TaraStellarState` an age, which `tara_sse_track_at` reads and `tara_buf_drop` frees. A refused allocation is `TARA_ERR_OUT_OF_MEMORY`, and a negative count `TARA_ERR_INVALID_PARAMETER`; unsorted or unphysical input still gives zeros and a warning | golden rows, class T; `tests/sse_winds.tcyr` |
| 22 | `[f32; 3]` and `[f64; 3]`, as fields, arguments, elements and results (`HrDiagramPoint`, `StarViz`, `EvolutionTrack`, `temperature_to_rgb`) | inline records `TaraF32x3` and `TaraF64x3` (D19), `x`, `y` and `z` for a place or red, green and blue; a result is filled through an out-pointer. JSON is 1.x's array of three | golden rows; `tests/soorat.tcyr` |
| 23 | a count is a `usize`, never negative | a negative one is `TARA_ERR_INVALID_PARAMETER`, with nothing changed | `tests/soorat.tcyr`, `tests/sse_winds.tcyr` |

## Consequences

- **Positive** — a consumer reads one table to migrate.
- **Negative** — the register has to be kept current in every part; the surface gate enforces the API half of it.

## Alternatives considered

- **Record differences in the CHANGELOG only.** Rejected: a gate cannot read prose.
