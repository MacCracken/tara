# Port parity: the probes' records

What was measured, how, and what it decided. The plan's probe list is [§5 step 5](tara-port-plan.md); P3–P6 join at M0
part 3. Class F reports join as modules land.

## P1 — the language forms, and D19's layout (2026-12-18, cyrius 6.7.21)

**Forms** (`scripts/probes/p1_lang.cyr`): 37 checks on raw bits, 0 failed, with the same output on x86_64 ELF, aarch64
(qemu) and PE (wine). They cover f64 parameters, results and fields; three-value returns and a seven-value out-record;
inline f32 and f64 records with their packed size, and `f32_from`'s ties to even; a `Result` carrying a record's address;
typed subscripts through `*f64` fields; tables with negative cells; an enum with a `_ =>` arm; positional literals at the
smallest subnormal, the smallest normal, the largest finite value and the spec's extremes; and Rust's `min` / `max` /
`clamp` NaN rules on the stdlib's helpers.

Two facts for the modules:
- Assigning a raw address to a `*T` variable warns. A fn declared `: *T` that returns the address is the silent form.
- `f64_min` and `f64_max` return the **second** operand when both are NaN or both are zeros of either sign.

**Layout** (`scripts/probes/p1_layout.cyr`, `run.sh --timing`): a step shaped like `hrdiag`'s, reading 20 cells of a track.

| Layout | ns a step, less the loop's floor | Against named fields |
|---|---:|---:|
| named fields, `t.tscls_1` | 27.2 | 1.00× |
| block pointers held in locals, `ts[1]` | 33.3 | 1.22× |
| `*f64` fields, `t.tscls[1]` | 35.9 | 1.32× |
| a fn call a cell, `ts_at(t, 1)` | 86.1 | 3.16× |

The least of seven processes on one pinned core, each the least of 101 alternating rounds. **The host was busy** (load
average 11.4–11.7 on 16 threads, another session's work), so read the order, not the digits: the minima spread 5.5 % for
named fields and about 21 % for the two pointer forms, whose best (37.2 and 39.8 ns with the floor) is still above the
named form's worst (32.8 ns). All four gave the same bits.

**Decision: named fields.** Every index into `a`, `zp`, `tscls`, `ts`, `lums` and `gb` in 1.1.0's SSE code is an integer
constant (808 of 808, counted in `giant.rs`, `track.rs`, `hrdiag.rs` and `evolv.rs`), so nothing needs a computed
subscript. The Fortran's 1-based numbers stay in the names (D11), a record copies by assignment with no allocation, and an
index out of range is a compile error. The plan had expected one of the other two forms.

**Static data**: the generated tables are 571 cells, 4,568 bytes. No build prints the compiler's large-static-data advisory.

## P2 — ganita's correctly rounded tier (2026-12-18, ganita 1.5.0 in cyrius 6.7.21, MPFR 4.2.2)

`scripts/oracle/cr_verify.py`, the full run: **2,690,357 arguments on each of the three targets, 0 mismatches**, and the
same bits and the same fast-path decisions on every target.

| Function | Arguments a target | From tara's ranges | Fell back to the accurate path | Accurate path forced on |
|---|---:|---:|---:|---:|
| `exp` | 449,996 | 200,000 | 13 | 20,049 |
| `expm1` | 399,997 | 150,000 | 1,064 | 20,049 |
| `ln` | 449,997 | 200,000 | 421 | 20,041 |
| `log10` | 469,997 | 220,000 | 4 | 20,041 |
| `pow` | 599,997 | 350,000 | 45 | 20,427 |
| `powi` (`pow_cr(x, n)`, and `x * x` at n = 2) | 320,373 | 140,000 | 9 | — |

`powi` covers the twelve exponents 1.1.0 uses, and 106,644 of its references were also checked against the exact rational
power rounded once. The script's self-test (`--tamper`) reports the planted error and exits 1.

**Not yet covered**: the arguments SSE really passes. The plan's P2 takes them from the model's log, and the model is M0
part 3. tara's ranges above come from the spec's formulas, literals and tables.

**One known difference, with no stand-in**: `pow(sNaN, ±0)` and `pow(1, sNaN)` give 1, where IEEE 754-2019 gives a quiet
NaN. ganita 1.5.1 (2026-12-18) fixes it; the pin has 1.5.0. Nothing in tara makes a signalling NaN, and JSON cannot carry
one. Plan §10, L6.

## P7 — Rust's `{}` text of an f64 (2026-12-18, bayan in cyrius 6.7.21)

`scripts/probes/p7_display.py`: **64,028 values on each target, 0 differ** from `golden.rust_display`, an exact-rational
search for the shortest digits under core::fmt's tie rule. The values are the specials, every power of two and of ten, the
spec's literals, the neighbours of 2^53 and 60,000 random ones.
