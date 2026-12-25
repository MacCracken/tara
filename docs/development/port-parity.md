# Port parity: the probes' records

What was measured, how, and what it decided. The plan's probe list is [§5 step 5](tara-port-plan.md). Class F reports join
as modules land.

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

`scripts/oracle/cr_verify.py`, the full run: **3,234,641 arguments on each of the three targets, 0 mismatches**, and the
same bits and the same fast-path decisions on every target. (Part 2 ran it on 2,690,357, before the model existed.)

| Function | Arguments a target | From tara's ranges | Logged from SSE | Fell back to the accurate path | Accurate path forced on |
|---|---:|---:|---:|---:|---:|
| `exp` | 472,544 | 200,000 | 22,548 | 15 | 20,049 |
| `expm1` (Planck's only; SSE calls none) | 399,997 | 150,000 | 0 | 1,064 | 20,049 |
| `ln` | 488,196 | 200,000 | 38,199 | 421 | 20,041 |
| `log10` | 551,064 | 220,000 | 81,067 | 4 | 20,041 |
| `pow` | 891,362 | 350,000 | 291,365 | 49 | 20,427 |
| `powi` (`pow_cr(x, n)`, and `x * x` at n = 2) | 431,478 | 140,000 | 111,105 | 12 | — |

The logged arguments are what the SSE model passes for 88 wind runs to 20 Gyr and 92 constant-mass stars at 12 ages each:
every distinct one, or an even sample of about 3,000 a star and function. `powi` covers the twelve exponents 1.1.0 uses, and
143,678 of its references were also checked against the exact rational power rounded once. Since the post-release audit the
script runs tara's own `_tara_powi`, which works these powers out in integers: the same 431,478 arguments on each target, 0
mismatches, and each compared with `pow_cr(x, n)` as well. The script's self-test
(`--tamper`) reports the planted error and exits 1.

**One known difference, with no stand-in**: `pow(sNaN, ±0)` and `pow(1, sNaN)` give 1, where IEEE 754-2019 gives a quiet
NaN. ganita 1.5.1 (2026-12-18) fixes it; the pin has 1.5.0. Nothing in tara makes a signalling NaN, and JSON cannot carry
one. Plan §10, L6. **Closed on 2026-12-24**, when the pin became cyrius 6.7.24 with ganita 1.5.1: `cr_verify.py` asks each function for a
quiet NaN on every target, and gets it. Its routine run (`--quick`) has 0 mismatches there, as with 1.5.0.

## P7 — Rust's `{}` text of an f64 (2026-12-18, bayan in cyrius 6.7.21)

`scripts/probes/p7_display.py`: **64,028 values on each target, 0 differ** from `golden.rust_display`, an exact-rational
search for the shortest digits under core::fmt's tie rule. The values are the specials, every power of two and of ten, the
spec's literals, the neighbours of 2^53 and 60,000 random ones.

## The CIE tables under the optics bridge (2026-12-18, prakash 2.15.2)

prakash's CIE 1931 table was compared with the CIE's own file (`CIE_xyz_1931_2deg.csv`, doi 10.25039/CIE.DS.xvudnb9b), and then its other 21
standard tables with theirs. A cell passes when it is the CIE's value, or that value rounded.

- **Three cells of 22 tables fail**: x̄ at 485 nm in the 1931 observer (0.05801 for 0.05795), illuminant D65 at 640 nm (83.69 for 83.70) and D50 at
  540 nm (100.75 for 100.76). Only the first is one tara reads. prakash 2.15.3 corrects all three and pins the tables by digests.
- **On tara**: the chromaticity x of a 5,772 K black body moves by 6 × 10⁻⁷, and no figure that the example prints changes. tara moved to 2.15.3 the
  same day: 951 of the bridge's 1,716 golden rows changed, in their last digits or, at eight temperatures on an edge of a colour, with the
  edge itself, and all match.

## kimiya's data under the nuclear bridge (2026-12-18, kimiya 2.0.2)

What the bridge takes from kimiya, and the tables beside it, were compared with their sources:

| Data | Source | Result |
|---|---|---|
| atomic weights | CIAAW, abridged standard atomic weights | of the 84 elements that have one, **2 lie outside its uncertainty**: helium 4.003 for 4.0026 ± 0.0001, and beryllium 9.012 for 9.0122 ± 0.0001 |
| isotopes' masses | AME2020 | all equal |
| 18 half-lives | NUBASE2020 and ENSDF | all agree |

kimiya 2.0.3 corrects the two, and tara's golden rows are made with it. The corrections move `tara_nuclear_mean_molecular_weight` by 1 part in 10,000 for pure helium, and about 1 in 100,000
for the Sun's mixture. Nothing else in the bridge uses them: the energies of the burnings come from the atoms' masses.

**kimiya 2.1.0's weights** (2026-12-24) follow the CIAAW's Standard Atomic Weights 2024, and were compared with
[that table](https://www.ciaaw.org/atomic-weights.htm) again:

- The 70 elements that have one value there have the same value in kimiya, with all its digits.
- 14 have an interval instead, and keep the one value that kimiya 2.0.3 had. 12 of these lie in the interval. Oxygen's 15.999 and thallium's 204.38
  are its lower end rounded.
- The other 34 have no standard weight.
- 35 weights differ from kimiya 2.0.3's, all of them among the 70: helium's by 0.5 parts per million, none by more than fluorine's 21.2. 187 of the bridge's 414 golden rows of
  mean molecular weights follow. No other row of the corpus changes.

## The SSE model (2026-12-18)

`scripts/oracle/model/` transcribes `sse.rs` and `sse/{giant,track,hrdiag,evolv}.rs`, one Python module each, under the
Rust names. Two independent checks hold it:

- **Its text**, by `model_check.py`: 116 functions, each spelling the same float literals as its Rust twin and making the
  same number of calls to every math method and every function of these files. 107 are identical; the other 9 differ in a
  listed way (a zeroed array written as a constructor, for example).
- **Its values**, by `sse_ref.py`: against Hurley's Fortran, below.

## P4 — how far correct rounding moves SSE (2026-12-18)

`scripts/oracle/sse_ref.py` runs the model twice: on MPFR (the reference), and on glibc's functions with
square-and-multiply `powi`, which is 1.1.0 as it ran.

| Grid | Rows | Stellar type differs | Equal | Within 1e-12 | Worst relative difference in M, M_c, L, R |
|---|---:|---:|---:|---:|---|
| winds, 0.5–150 M☉ | 1,056 | 0 | 590 | 1,053 | 5.7e-8 (Z = 0.03, 60 M☉, the black hole) |
| constant mass, 0.5–250 M☉ | 1,104 | 0 | 869 | 1,104 | 2.0e-15 |

The step count differs in 2 wind runs. **The 32 pinned rows stay within 1.1.0's tolerance**, which is 1e-9 for both tests
(the plan says 1e-10 for one): every type holds, 27 rows are within 2e-16 of 1.1.0's value, and the worst is 6.5e-13
(Z = 0.001, 1.5 M☉, TP-AGB). So the rows take the oracle's values (ADR 005) and no divergence row is needed for them.

## P6 and class F (2) — against Hurley's Fortran (2026-12-18)

AMUSE's copy at commit `9f8c7af0`, built by gfortran 16.2.1 at `-O0 -ffp-contract=off` with `fortran/driver.f90`.

- **The pinned rows**: all 32 reproduced, 27 to the last digit, the worst 9.8e-14.
- **Coefficients**: `zpars` at 7 metallicities is bit-identical; `star` for 210 stars and 84 helium stars is within 4.2e-16
  of the model on glibc's rounding, and 1.4e-15 of the accurate model.
- **Integer powers**: gfortran's `x**n` gave exactly square-and-multiply's value, for 400 arguments at each of 12
  exponents, so 1.1.0's `powi` and the Fortran agree, and neither is a cause of residue here. Both miss the correctly
  rounded power often: in 109 of 400 at n = 3, and 381 of 400 at n = 40. That is ADR 002 row 11, measured.

| Grid | Model on | Type differs | Within 1e-12 | Within 1e-9 | Worst |
|---|---|---:|---:|---:|---|
| winds | glibc | 0 of 1,056 | 1,047 | 1,056 | 1.7e-11 |
| winds | MPFR | 0 of 1,056 | 1,046 | 1,054 | 5.7e-8 |
| constant mass | glibc | 0 of 1,104 | 935 | 945 | see below |
| constant mass | MPFR | 0 of 1,104 | 935 | 945 | see below |

**The 159 constant-mass rows past 1e-9 are all accounted for**, and 1.1.0's CHANGELOG had named each cause:
- 96 massless remnants: 1.1.0 reports no core where SSE leaves M_c,max in the variable.
- 3 rows at 250 M☉, Z = 10⁻⁴, where SSE's R_TMS fit is negative and its radius NaN; 1.1.0 floors it.
- 60 rows near phase ends, where `evolv1` steps past an event that 1.1.0's constant-mass path locates exactly. This was a
  claim, and is now checked: the model's own integrator at η = 0 agrees with the Fortran to 1e-9 in every row but the 3 NaNs.

**A difference from Hurley's original that 1.1.0 did not record.** Besides the two mass caps, `star.f` gives a star of 100
M☉ or more no nuclear timescale past helium ignition; at constant mass the original then stops with a FATAL ERROR. COSMIC
comments that rule out with the caps, and 1.1.0 follows it. The comparison from 100 M☉ up uses a build without the three.

The grids are rebuilt: 1.1.0's CHANGELOG gives its ranges (1,056 and 966 rows), not its rows.

## P3 — 1.x JSON (2026-12-18, bayan in cyrius 6.7.21)

`scripts/probes/p3_json.py`, on x86_64 ELF, aarch64 (qemu) and PE (wine):
- **1,644 documents of the 26 serde types, 0 differ.** The model writes each from the types' recorded Rust declarations
  (`model/jsontext.py`); a Cyrius driver parses it with bayan, walks the tree and writes it back, each leaf as its declared
  type, byte for byte. They include every enum variant, `TaraError`'s tagged form, `null` options, empty and nested arrays,
  f32 fields, escapes, controls and non-ASCII text.
- **80,040 f64 and f32 values, 0 differ**, the non-finite ones written `null`.

The model's float text was itself checked against **25,837 values recorded from the real serde_json and Rust** by bayan's
own oracle (zmij 1.0.23, the formatter 1.1.0 locks): 0 differ. That check found a slip in the first version of the model,
which wrote `1.8e16` where serde_json writes `1.8e+16`.

Not covered, because it is the codecs' work (M1 onward): missing fields, wrong types and refusals.

## P5 — what SSE will cost (2026-12-18)

`scripts/probes/p5_cost.py` counts each SSE bench's transcendentals in the model and multiplies by each primitive's cost in
Cyrius, timed over arguments logged from SSE. It is a floor: arithmetic and calls come on top.

- **A step of the wind integrator makes about 102 transcendental calls**, 73 of them `pow` and 16 `powi` (the Sun to 20 Gyr:
  943 steps).
- **Cost a call**, ns: `exp` 46, `ln` 57, `log10` 82, `pow` 151, and 151 at an integer exponent.

| Bench | 1.1.0, ns | transcendentals | floor in Cyrius, ns | against 1.1.0 |
|---|---:|---:|---:|---:|
| `sse_zams_luminosity` | 58 | 8 | 1,142 | 19.7× |
| `sse_t_bgb` | 67 | 2 | 233 | 3.5× |
| `sse_ms_properties` | 901 | 64 | 8,786 | 9.8× |
| `sse_model_new` | 2,613 | 129 | 18,030 | 6.9× |
| `sse_timescales` | 4,214 | 206 | 28,781 | 6.8× |
| `sse_evolve_constant_mass_core_he_burning` | 4,952 | 258 | 36,037 | 7.3× |
| `sse_evolve` (main sequence) | 19,456 | 1,349 | 185,988 | 9.6× |
| `sse_evolve_core_he_burning` | 1,277,896 | 62,202 | 8,728,281 | 6.8× |
| `sse_evolve_tp_agb` | 1,708,797 | 83,656 | 11,729,781 | 6.9× |
| `sse_evolve_white_dwarf` | 1,295,295 | 96,688 | 13,557,049 | 10.5× |
| `sse_model_evolve_track_40_ages` | 1,561,634 | 97,168 | 13,624,895 | 8.7× |

**What it means**: expect SSE in Cyrius at about 7 to 10 times 1.1.0's time, and 9–14 ms for a late-phase `evolve` with
winds. Speed is measured, not gated (plan §9). `pow` and `powi` are 94–95 % of the integrator's floor, so the two ways to
lower it are the plan's own: fewer calls (splitting `star`, 2.1) and a faster correctly rounded integer power.

**Read the costs to about 15 %.** The host was busy with another session's work (load average 13.5 on 16 threads) and the
processes' minima spread 43–75 %. The least values are 6–18 % above kimiya's record from a quiet host (39, 77 and 133 ns for
`exp`, `log10` and `pow`), so the floors above are, if anything, slightly high.

## Class F (1) — the closed-form physics on 1.1.0's primitives (M2, measured)

`scripts/oracle/glibc_diff.py` recomputes each golden row on what 1.1.0 ran on, this host's glibc and compiler-builtins' `powi`,
and compares it with the correctly rounded row. No enum, integer or text differs: 1.1.0 and the port classify every star of the
grid alike. The functions not listed are identical.

Part 1 (2026-12-18, `star`, `classification`, `luminosity`):

| Function | Rows | differ | largest, ulp |
|---|---:|---:|---:|
| `luminosity_from_radius_temp` | 1,059 | 167 | 2 |
| `luminosity_solar` | 1,059 | 126 | 3 |
| `absolute_bolometric_magnitude` | 228 | 1 | 1 |
| `distance_modulus` | 213 | 5 | 1 |
| `apparent_magnitude` | 415 | 6 | 2 |
| `absolute_magnitude` | 415 | 6 | 1 |
| `bolometric_correction` | 259 | 1 | 1,048,576 |

The first two are `powi(4)`, which squares twice and so rounds twice. The last is at 6,000 K, where glibc's `log10` is 1 ulp
off: the fit's terms, tens of thousands each, cancel to −0.045, so that one unit becomes 7.3e-12 of a magnitude.

Part 2 (2026-12-18, `atmosphere`, `spectral`, `bridge`):

| Function | Rows | differ | largest, ulp |
|---|---:|---:|---:|
| `log_surface_gravity` | 597 | 11 | 1 |
| `grey_atmosphere_temperature` | 401 | 23 | 1 |
| `planck_radiance` | 1,113 | 202 | 3 |
| `planck_radiance_nm` | 1,059 | 212 | 3 |
| `gaussian_profile` | 299 | 1 | 1 |
| `pseudo_voigt_profile` | 450 | 20 | 2 |

The Planck function's are `powi(5)`.

Part 3 (2026-12-18, `nucleosynthesis`, `evolution`):

| Function | Rows | differ | largest, ulp |
|---|---:|---:|---:|
| `pp_chain_rate` | 359 | 123 | 2 |
| `cno_cycle_rate` | 392 | 1 | 1 |
| `triple_alpha_rate` | 344 | 72 | 3 |
| `main_sequence_lifetime` | 226 | 1 | 1 |

The first and third are `powi` again. Every phase, remnant and dominant process is the same, at ages placed on each phase's own
boundary included.

## Class F (1) — SSE's main sequence on 1.1.0's primitives (M3, 2026-12-18, measured)

The same comparison for the sixteen functions of M3, over M from 0.1 to 250, six metallicities and every break point of the fits:

| Function | Rows | differ | largest, ulp |
|---|---:|---:|---:|
| `zams_luminosity` | 1,016 | 378 | 5 |
| `zams_radius` | 1,016 | 390 | 6 |
| `zams_temperature` | 1,016 | 304 | 4 |
| `zams_properties` | 1,016 | 538 | 5 |
| `t_bgb` | 1,016 | 12 | 7 |
| `ms_lifetime_myr` | 1,016 | 12 | 2 |
| `ms_lifetime` | 1,016 | 13 | 2 |
| `tms_luminosity` | 1,016 | 190 | 4 |
| `tms_radius` | 1,016 | 90 | 14 |
| `tms_temperature` | 1,016 | 95 | 4 |
| `ms_luminosity` | 1,889 | 627 | 8 |
| `ms_radius` | 1,889 | 612 | 6 |
| `ms_temperature` | 1,889 | 491 | 7 |
| `ms_properties` | 1,884 | 956 | 8 |
| `lbgb` | 1,016 | 10 | 8 |
| `rgb_radius` | 1,051 | 6 | 1 |

Inside the fits' own range (0.1 to 100 solar masses, Z from 0.0001 to 0.03) the largest relative difference is 1.9e-15, in
`tms_radius`. SSE's reference values in 1.1.0's tests hold at their 1e-9.

## Class F (1) — SSE's giant branch on 1.1.0's primitives (M4, 2026-12-18, measured)

| Function | Rows | differ | largest, ulp |
|---|---:|---:|---:|
| `hg_luminosity` | 1,037 | 125 | 3 |
| `hg_radius` | 1,037 | 85 | 3 |
| `rgb_luminosity` | 1,037 | 3 | 11 |
| `GbCoeffs::new` | 75 | 75 | 12 |
| `GbCoeffs::lbgbf` | 506 | 1 | 1 |
| `GbCoeffs::lbagbf` | 1,012 | 4 | 2 |
| `GbCoeffs::mcheif` | 1,012 | 205 | 5 |
| `GbCoeffs::mcagbf` | 506 | 70 | 1 |
| `GbCoeffs::thef` | 2,046 | 275 | 18 |
| `GbCoeffs::tblf` | 506 | 13 | 5 |
| `GbCoeffs::lzahbf` | 1,540 | 374 | 88 |
| `GbCoeffs::rzahbf` | 1,540 | 159 | 5 |
| `lmcgbf` | 162 | 1 | 1 |
| `lzhef` | 152 | 67 | 3 |
| `rzhef` | 152 | 18 | 2 |
| `themsf` | 152 | 56 | 2 |
| `rhehgf` | 64 | 1 | 45 |

`star`, the whole of `star.f`, has 8,886 rows of 33 cells. All but a handful agree to 1.3e-15. The exceptions are rows placed on a branch
on purpose, such as a star whose current mass is exactly its core's: there the last bit of glibc's `pow` tips 1.1.0 into the other
branch, and a time or a luminosity changes. Every such row was checked to sit on a branch.

## Class F (1) and (3) — constant-mass evolution against 1.1.0 (M5, 2026-12-18, measured)

`hrdiag.rs` and the public functions on it, on 1.1.0's primitives. The last column counts the rows where 1.1.0 finds another
stellar type.

| Function | Rows | differ | largest difference | another type |
|---|---:|---:|---:|---:|
| `evolve_with` | 3,081 | 585 | 1.1e-13 | 0 |
| `evolve_helium_star_with` | 1,410 | 192 | 2.7e-12 | 7 |
| `timescales` | 407 | 221 | 6.0e-16 | 0 |
| `evolve` | 9,582 | 1,814 | 5.1e-13 | 8 |
| `remnant_formation_time` | 490 | 6 | 1 ulp | 0 |
| `main_sequence` | 108 | 42 | 5 ulp | 0 |
| `hg_end_core_mass` | 492 | 60 | 1 ulp | 0 |
| `hg_end_radius` | 489 | 2 | 2 ulp | 0 |
| `agb_end` | 488 | 93 | 2 ulp | 0 |
| `giant` | 928 | 226 | 5.3e-13 | 0 |
| `core_luminosity_radius` | 3,936 | 736 | 48 ulp | 0 |
| `core_helium_burning` | 3,303 | 1,144 | 5.4e-12 | 0 |
| `helium_star` | 2,588 | 338 | 5.0e-12 | 26 |

- `core_reaches_total_mass` answers with a moment and a kind: of 2,115 rows 73 differ in the time, and 15 in the kind.
- **Every row of another type or kind (56) is within one ulp of where the type changes.** The grid puts ages on those edges on
  purpose, and there the last bit of glibc's `pow` decides for 1.1.0.
- The largest relative differences come where a star changes fastest: `evolve`'s eight above 1e-13 are all on the asymptotic giant
  branch of 1.86 to 1.9 solar masses at Z = 0.004, `helium_star`'s in the last ten-thousandth of a helium giant's life, and
  `core_helium_burning`'s on the age its blue loop starts at.
- **The 16 pinned constant-mass rows**: the same 16 types, and 45 of their 48 numbers are 1.1.0's to the bit. The worst is off by
  1.7e-16. They are gated as golden rows on the accurate values, and `tests/sse_evolve.tcyr` holds them to 1.1.0's own 1e-9.
- The one difference that is not rounding is ADR 002 row 20, a light helium star without winds.

## Class F (1), (2) and (3) — evolution with winds against 1.1.0 and the Fortran (M6, 2026-12-18, measured)

Measured again with the integrator landed; the figures are M0's, above, because the model they come from has not changed and the port
gives its every bit.

- **The 16 pinned winds rows** hold 1.1.0's values at its own 1e-9: the same 16 types, the worst number 6.5e-13 off (Z = 0.001, 1.5 solar
  masses, on the thermally pulsing branch). `tests/sse_winds.tcyr` holds them, and the accurate values are golden rows.
- **The winds grid**, 1,056 rows: no stellar type differs between the accurate values, 1.1.0's rounding and Hurley's Fortran. Against
  1.1.0's rounding 1,054 rows agree to 1e-9 and the worst is 5.7e-8; the number of steps differs in 2.
- `mlwind` alone, on 1.1.0's primitives: 27 of 1,632 rows differ, each by 1 ulp.

## Class F (1) — what soorat draws, on 1.1.0's primitives (M7, 2026-12-18, measured)

Every colour, B-V, point of the HR diagram and star of a field is 1.1.0's to the bit. Before the narrowing to f32 only 3 of the 236
stars differ, by 1 ulp of an f64 in their magnitude. Tracks and spectra differ as the functions under them do:

| Function | Rows | differ | largest, ulp |
|---|---:|---:|---:|
| `EvolutionTrack::from_sse_ms` | 49 | 37 | 7 |
| `SpectralProfile::from_star_blackbody` | 52 | 37 | 7 |
