# 003 — Correct rounding, and Rust's float semantics

**Status**: Accepted (D10). P2 verifies the tier over tara's arguments before M1; its result is appended here.
**Date**: 2026-12-18

## Context

1.1.0 calls glibc's `pow`, `exp`, `log`, `log10` and `expm1`, which misround a small fraction of arguments, and
compiler-builtins' `powi`, which rounds at every multiply. Cyrius's builtin `exp` and `ln` are within 1 ulp but not
correctly rounded, and differ between x86_64 and aarch64. SSE's integrator feeds each step into the next, so a one-ulp
difference can move a step boundary.

## Decision

- **Every transcendental is correctly rounded in binary64**, through thin private wrappers (`_tara_exp`, `_tara_expm1`,
  `_tara_ln`, `_tara_log10`, `_tara_pow`) over ganita's `ganita_f64_*_cr`, so a later swap is one file. `sqrt` is the
  hardware's, already correctly rounded.
- **`powi(x, n)` is xⁿ, correctly rounded**: `pow_cr(x, n)`, computed as `x·x` at n = 2, which is the same value.
- **`10f64.powf(x)` stays `pow(10, x)`**, the spec's operation.
- **Rust's NaN rules hold.** `min` and `max` ignore a NaN on either side; `clamp` passes a NaN through. The stdlib's
  6.7.21 `f64_min`, `f64_max` and `f64_clamp` do the same. The ±0 and two-NaN cases are pinned by rows.
- **Operation order is the spec's**, with no regrouping.

## Consequences

- **Positive** — the same bits on x86_64 ELF, x86_64 PE and aarch64; class C is gated at 0 ulp.
- **Negative** — a `pow` costs about 133 ns in kimiya's record, and 1.1.0 has 230 `powf` and 64 `powi` sites. P5
  predicts the cost; it is measured, never gated.
- **Neutral** — values differ from 1.1.0's in the last place on some rows. Class F (1) lists them (ADR 002 rows 10, 11).

## Alternatives considered

- **Transcribe `__powidf2`.** Rejected: 1.1.0's bits there are a rounding error, not the accurate value.
- **Vendor kimiya's primitives**, as the 6.7.18 ports do. Unneeded at 6.7.21: ganita's tier is the same code.
- **The stdlib builtins.** Rejected: not correctly rounded, and not identical across targets.
