# tara — Current State

> Refreshed every milestone part. `CLAUDE.md` is preferences, process and procedures (durable); this file is **state**
> (volatile).

## Version

**2.2.0**, cut 2026-12-24 and not tagged yet: the move to cyrius 6.7.24, with prakash 2.16.0, ushma 2.1.0, kimiya 2.1.0 and hisab 3.6.0. Mean molecular weights
follow kimiya's better atomic weights, and the optics bridge keeps its own copy of the observer's table ([below](#220-cyrius-6724-2026-12-24)).

**2.1.2**, [released](https://github.com/MacCracken/tara/releases/tag/2.1.2) 2026-12-21: a heap overflow, in a `TaraBuf` used for a text and then for states or lines. `cap` counts bytes now, and
`tests/buffers.tcyr` holds every function that fills a buffer to it. falak 2.1.1 and jyotish repaired the same fault in theirs. falak's stellar bridge does not reach
tara's: it keeps its buffers for tracks alone.

**2.1.1**, [released](https://github.com/MacCracken/tara/releases/tag/2.1.1) 2026-12-19 (f760665): the faster winds. [2.1.0](https://github.com/MacCracken/tara/releases/tag/2.1.0) (2026-12-18, a5629d8) is the three bridges. [2.0.1](https://github.com/MacCracken/tara/releases/tag/2.0.1)
(2026-12-18, 99e62d5) is what the post-release audit changed in 2.0.0. [2.0.0](https://github.com/MacCracken/tara/releases/tag/2.0.0) (2026-12-18, cbf3368)
is the port of the Rust crate 1.1.0 (tag `1.1.0`, crates.io 2026-12-12), which is the last Rust release and the port's functional spec.

## Port progress

The plan of record is [`tara-port-plan.md`](tara-port-plan.md); its decisions D1–D19 are in
[ADR 001](../adr/001-cyrius-port-rust-spec-accuracy-reference.md).

| Part | Status |
|---|---|
| M0 part 1: steps 0–3 (freeze, scaffold, repairs, ADRs 001–005, manifest) | done 2026-12-18 (a62d326) |
| M0 part 2: the oracle core (`mpfr_ref`, `golden`, `rustsrc`, `spec_facts`, `gen`, `literals`, `cr_verify`); P1, P2, P7 | done 2026-12-18 (814a8a6) |
| M0 part 3: the SSE model, the Fortran build; P3–P6, and P2 on SSE's arguments | done 2026-12-18 (1165a08, whose title says part 4) |
| M0 part 4: `gates.sh`, the ledgers, the upstream review; CI runs the gates. **M0 is complete** | done 2026-12-18 (bcba10d) |
| M1 part 1: `mathx`, `owned`, `error`; the golden `math` and `error` modules; `constants.rs`'s tests | done 2026-12-18 (bde5c68) |
| M1 part 2: `json` with the error codec, `logging`, and the fuzz harness for both readers. **M1 is complete** | done 2026-12-18 (13b0657, whose title says M2) |
| M2 part 1: `star`, `classification`, `luminosity` | done 2026-12-18 (a3598a0) |
| M2 part 2: `atmosphere`, `spectral`, `bridge` | done 2026-12-18 (77b2e1c) |
| M2 part 3: `nucleosynthesis`, `evolution`. **M2 is complete** | done 2026-12-18 (8819fbc) |
| M3: SSE's main sequence. **M3 is complete** | done 2026-12-18 (9c09f6d) |
| M4: SSE's giant branch and timescales. **M4 is complete** | done 2026-12-18 (ad86e38) |
| M5: `hrdiag` and constant-mass evolution. **M5 is complete** | done 2026-12-18 (bb6dd6a) |
| M6: evolution with winds, and the model of a metallicity. **M6 is complete**, and SSE with it | done 2026-12-18 (97feb2f) |
| M7: soorat's structs. **M7 is complete**, and 1.1.0's whole surface with it | done 2026-12-18 (2b5174b) |
| M8: the release's parts. **M8 is complete**, and the port with it | done 2026-12-18 (69eea25) |
| 2.0.0: `VERSION`, the bundle, the changelog, the release workflow | done 2026-12-18 (cbf3368), released the same day |
| 2.0.1: the post-release audit | done 2026-12-18 (99e62d5), tagged the same day |
| 2.1.0: the optics and thermal bridges | done 2026-12-18 (c8dc894) |
| 2.1.0: the nuclear bridge | done 2026-12-18 (d3512ec), on kimiya 2.0.3 with the release (a5629d8) |
| 2.1.1: faster wind integration | done 2026-12-18 (f760665), released 2026-12-19 |
| 2.1.2: a buffer's capacity in bytes | done and released 2026-12-21 |
| 2.2.0: cyrius 6.7.24 and the bridges' new tags | cut 2026-12-24 |

The split of M0 into parts follows the sibling ports; the plan fixes only its steps.

### M8, 2026-12-18

- **All 212 of 1.1.0's tests are accounted for.** `tests/integration.tcyr` has its 11 integration tests and its documentation's
  example, on `dist/tara.cyr` as a consumer takes it. The gate on the ledger is now `--complete`.
- **The three examples** (`docs/examples/`) print what the accurate model computes, to the byte, and the gates hold them to it on three
  targets. They share `print.cyr`, Rust's number formats from a double's exact digits, which agreed with Python's on 4,818 numbers
  chosen for their ties, carries and extremes.
- **`docs/guides/migration-2.0.md`**, from ADR 002. Every block of code in it and in the README was compiled and run in a project that
  takes tara as a dependency, and the links gate now also checks that each tara name they use is in the bundle.
- **No change to the library**: `src/` and `dist/` are M7's, so there are no new benchmarks and no fault run.

### M7, 2026-12-18

- **`src/soorat.cyr`**: the five structs soorat draws, their makers, the two colour functions and the JSON. 43 public items, 20 tests and
  the last 4 bench twins. **1.1.0's public surface is carried whole, 360 of 360 items.**
- **Records that own memory** follow one rule (ADR 002 row 5): `_init`, `_new`, `_default` and `_clone` make a new one, and everything
  else replaces what it holds or, when it fails, leaves it as it was. `tests/soorat.tcyr` refuses every allocation that filling, copying
  and reading the four of them make, one at a time: nothing leaks, and each record is as it was.
- **An f32 from JSON is read as serde reads one**: a number with a point or an exponent is rounded to f64 and then to f32, and an integer
  at once, which differ in the last place past 2^53. serde_json has a one-step reader too, but only under a feature 1.1.0 does not turn
  on.
- **1,281 golden rows**, and 4,046 of JSON in all. The replay found no difference in the port. It did find rows without outputs,
  which a generator bug had written, and refused them; the row writer now refuses to write one.
- **The fuzzer** reads tracks and star fields too: 100,000 damaged inputs, no promise broken.
- **Planted faults**: 71. The first run missed 11: six showed missing tests, which are there now, and five change nothing.

### M6, 2026-12-18

- **`src/sse_evolv.cyr`**, Hurley's `evolv1.f` with `mlwind.f`, `deltat.f` and the `hrdiag.f` that changes the star it is given; and
  **`src/sse_model.cyr`**, `TaraSseModel` and `tara_sse_model_evolve_track`. `src/sse.cyr`'s functions make a model for each call. 17
  public items, 22 tests, 9 bench twins, 6 events. The plan's three steps (§7) were done in one part, each checked before the next.
- **11,145 golden rows for `evolv.rs`**. 1,233 are trajectories (class T), the plan's 1,056-row grid among them: 334,740 steps, each
  compared in eleven fields by a digest a run. Every one matched on the first replay. A full log would be hundreds of megabytes; a run's
  row holds one step whole, to show where a difference lies.
- **Every change of type a step may make**, 29 of them, is in a table from 6,240 random runs of the model, and
  `tests/sse_winds.tcyr` holds every step of 96 stars to it, with no mass gained and no light lost.
- **Two warnings**: the step limit needs an age without end, and the radius control gives up in none of those runs, so its test hands
  it a star whose radius is wrong.
- **Planted faults**: 98. The first run missed 22. Fourteen showed missing rows or tests, which are there now: stars on M_HeF, on the
  hook's mass and of 1.6, cores that are the star to the bit, a remnant of just the greatest neutron star's mass, a core of 1.6 at the
  asymptotic branch's base, 0.1 solar masses with winds, and one age asked for twice. The other eight change nothing: six by
  arithmetic, one needs two fits to meet on one double, and one, a helium giant that loses its whole envelope in a step, is in none of
  1,920 runs.
- **The generator** works in five processes, and its `--committed` check no longer makes the rows it does not compare.

### M5, 2026-12-18

- **`src/sse_hrdiag.cyr`**, Hurley's `hrdiag.f` as a function of the age; **`src/sse_types.cyr`**, five enums and three records with
  their JSON; and in `src/sse.cyr` `tara_sse_timescales` and the two `_with` evolutions. 79 public items, 12 tests, 3 bench twins, 2
  events. The types have a file of their own because `sse_hrdiag` needs them and `sse` needs both.
- **Winds waited for M6**: until then both evolutions refused them.
- **28,104 golden rows for `hrdiag.rs`** and 4,898 for the public functions, among them the constant-mass grid. 1.1.0's own 966 rows
  were never recorded, so the plan's grid is `sse_ref.py`'s rebuilt one, of 1,104. On the first replay all but two matched: I had
  turned `r <= rx` round, which a NaN tells apart.
- **1.1.0 has one thing wrong, and the port does it right** (ADR 002 row 20): a helium star too light to burn helium becomes a white
  dwarf and then comes back to life. 1.1.0's own integration with winds and SSE's text both keep the white dwarf. A search of 343,200
  states of ordinary stars found no other type that goes back, and no state a star cannot be in.
- **Planted faults**: 101. The first run missed 31. Seven showed holes and have rows or tests now: envelopes stripped from stars on
  M_HeF and M_FGB, a white dwarf of just 0.0005 and a remnant of just the greatest neutron star's mass, a core of 7.6, a core whose
  time rounds to before the giant branch starts, and options that differ in one choice. The other 24 change nothing: by arithmetic,
  or by a search of up to 60,000 stars. Two of those need two fits to land on the same double, and two guard states that only winds
  make.
- **The model** reads serde's field defaults now, in an object and in an array that stops short, and `glibc_diff.py` compares whole
  states, counting the rows 1.1.0 gives another type.

### M4, 2026-12-18

- **`src/sse_giant.cyr`**, `zcnsts.f`'s giant-branch half and `zfuncs.f`; **`src/sse_track.cyr`**, `star.f`; and **`src/sse.cyr`**,
  the four public functions on them. 35 Rust functions, 3 tests, 3 bench twins. The two records have named fields in the
  Fortran's numbers (`c.a_16`, `t.tscls_4`), as P1 decided.
- **Two readings of one text.** The Cyrius was written from the Rust, not from the Python model, so the golden rows compare two
  independent transcriptions. Every row matched on the first replay.
- **15,855 and 8,886 golden rows**: the 92 coefficients whole at 75 metallicities, each fit on them, and `star.f` whole for types 0 to
  15. The masses at which `star.f` branches are bisected from the running model to neighbouring doubles.
- **Planted faults**: 85. The first run missed 23. Four showed holes and have rows now: a join whose two sides differ at one
  metallicity in five but at none of the grid's, the nuclear time at the core's mass at helium ignition, stars on M_FGB that
  have lost most of their mass, and a radius close to the core's. The other 19 change nothing, by arithmetic or by comparing both
  sides of the join at up to 1,500 metallicities; one needs two fits to land on the same double, and a search of 300
  metallicities found no such star.
- **The blue loop's share of helium burning steps at M_FGB** for Z of 0.004 and above, in the spec and the port alike. A new test
  had assumed that it did not.
- **The model** had twelve more divisions that Rust answers with an infinity, all on extreme input.

### M3, 2026-12-18

- **`src/sse_ms.cyr`**: the zero-age and terminal-age anchors, t_BGB and the lifetime, luminosity and radius along the main
  sequence with their hook, L_BGB and the giant's radius. 43 Rust functions, 24 public items, 39 tests, 10 bench twins. The
  coefficients keep the numbers SSE's `zcnsts.f` gives them.
- **30,791 golden rows.** The fits change formula at masses that depend on the metallicity. The emitter reads those masses from
  the running model (20 to 31 at each of six metallicities) and puts a row on each and one ulp to either side.
- **The private fits have rows too.** The first fault run missed 27 of 73. Most moved a boundary by one value, and a public result
  ends in `10^x`, which rounds such a last bit away. With rows of their own, five more are caught. The other 22 change nothing:
  fourteen by arithmetic, and eight that depend on the metallicity were compared bit by bit at 5,000 metallicities.
- **The model had two divisions that Rust answers with an infinity** and Python refuses, in the hook's time at a mass of 0. Only
  bad input reaches them.
- **1.1.0 against the accurate values** ([port-parity.md](port-parity.md)): within 1.9e-15 everywhere in the fits' range.
- **A record of f64s** has one shared codec now (`_tara_json_write_f64s`), which `HrPosition` uses as well.
- **Speed**: 6 to 32 times 1.1.0's, as P5 foresaw, at a load of 21 to 32 from another session's work.

### M2 part 3, 2026-12-18

- **The last two closed-form modules**: ten functions, four enums with their JSON, two log events, and 30 tests. M2's 150 public
  items and 98 tests are all in.
- **3,710 golden rows.** A star's phase changes at fractions of its own main-sequence lifetime, so the rows put ages on those
  very boundaries, and one ulp to each side, for 15 masses.
- **1.1.0 against the accurate values**: four of the ten functions differ, by at most 3 units in the last place, and no phase,
  remnant or process does.
- **M2's range-edge sweep** (plan §6.1) is in the grids: every branch point of the eight modules on both sides, and NaN, the
  infinities, zeros and the extremes in every argument.
- **Planted faults**: 41. Two were missed, and neither changes a result.

### M2 part 2, 2026-12-18

- **22 functions on plain values**, all three files whole: 26 of M2's 150 public items (four are log events) and 32 of its 98
  tests.
- **The row finder had a hole**: `luminosity_class_to_abs_magnitude` writes its parameter's type with its full path, and was
  passed over in silence. Paths are now read, and a public function the finder cannot make rows for is an error.
- **1.1.0 against the accurate values**: six of the 22 functions differ, by at most 3 units in the last place
  ([port-parity.md](port-parity.md)).
- **Planted faults**: 42. Five were missed. Four change nothing, being exact factors of 2 or a product of constants. The fifth
  showed that the grids never crossed a special value with an edge; they now cross every pair, which added 3,060 rows, and it is
  caught.
- **The benches' floor was unfair**: one function chose among them, so the floor paid for every comparison and three twins cost
  less than nothing. Each is now its own function. Part 1's eight figures are replaced.
- **`_tara_log2` and `_tara_log3`** send the event of a formula that refuses its input, on its cold path.

### M2 part 1, 2026-12-18

- **Three modules at once**, because they call each other: `star` derives a class from `classification`, whose `hr_region`
  needs `luminosity`. 76 of M2's 150 public items and 36 of its 98 tests.
- **The model** has `star.py`, `classification.py` and `luminosity.py`, and `model_check.py` now covers every modelled file. The
  call counts it compares are recorded for all of 1.1.0's files (14 new facts, none changed).
- **Golden rows and their dispatcher are found, not listed**: `emit/physics.py` takes every public function on plain values
  from the spec's record and makes its grid from its parameters' names, and `gen.py` writes `tests/parity_fns.cyr`, which
  calls them and the JSON codecs. A landed function cannot be left out of the corpus. The later parts and M3 reuse both.
- **1.1.0 against the accurate values** (`glibc_diff.py`, [port-parity.md](port-parity.md)): the same class, region and text
  everywhere, and magnitudes and luminosities within 3 units in the last place, but for one bolometric correction that
  cancellation moves by 7e-12.
- **Numbers that are no enum variant** are refused wherever a star is built or written (ADR 002 row 19).
- **Planted faults**: 39. Six were missed: four showed holes, closed by crossing the grids' edges and one more test; one was a
  guard the compiler makes redundant, now removed; one changes nothing. Run again, only that last one is missed.
- **`bench-history.sh` misread a bench of poor resolution as 0.** It now takes the first two figures only and refuses a 0. No
  committed row was affected.

### M1 part 2, 2026-12-18

- **`src/json.cyr`**: the writers and readers every codec is made of, and `TaraError`'s codec. `StarBuilder`, with a codec in
  the parity suite until `star.cyr` lands, exercises the struct, `Option` and enum forms. f32 fields, arrays and serde's
  defaults come with their first types (M5–M7).
- **The models come from the sources**: serde_json's reader and tracing-subscriber's filter list are transcribed from the
  versions `Cargo.lock` pins, read as text. They were checked against what rasayan recorded from the real crates: 1,145
  reader decisions and 111 filter lists, 0 differ.
- **1.1.0 did not read back its own JSON exactly**: 2,178 of 20,000 values between 1e-3 and 1e10 came back 1 ulp off. The port
  reads every one to the bit (ADR 002 row 15).
- **`src/logging.cyr`**: 1.1.0's events and `TARA_LOG`, on sakshi alone, compiled in only with `-D TARA_LOGGING`.
- **`owned.cyr`** gained `TaraRegion`, scratch memory given back all at once, so that a read leaves nothing on the stdlib's
  heap, which never frees.
- **`tests/tara.fcyr`** fuzzes both readers: 60,000 seeded inputs, about 16,000 of them read.
- **Ledgers**: 1.1.0's 16 log events joined its gated surface (360 items now), and the test ledger can record a test of
  something an ADR 002 row drops.
- **Planted faults**: 35 in the new code, one at a time. Four were missed: two showed holes in the tests, now closed, one a
  rule no type can reach, now removed, and one changes nothing a caller can see. The run checks an unmodified copy first,
  because its first version counted a test that was failing without any fault.

### M1 part 1, 2026-12-18

- **`src/mathx.cyr`**: thin typed wrappers over ganita's correctly rounded tier, `powi` as xⁿ rounded once, and `max` /
  `min` / `clamp` with Rust's NaN rules. The stdlib's versions return untyped words, which cannot stand in an f64
  expression without a warning; a test holds the two to the same answers.
- **`src/owned.cyr`**: `TaraBuf`, owned memory with fallible growth, on the stdlib's freeing allocator
  (`fl_allocator()`, new in 6.7.21) or any the caller names. No stand-in was needed.
- **`src/error.cyr`**: the codes, `TaraError`, its Display text, and the message of a rejected value for `star` (M2). Its
  JSON codec is part 2's, so `error.rs` has not landed.
- **The golden corpus** has 5,934 rows, all bit-identical on the four configurations. The `math` inputs are made with
  MPFR, never with Python's `**`, so the digests do not depend on the host.
- **The leak checks were vacuous at first**: `fl_live_count()` counts only in poison mode. The suites now turn it on.
- The scaffold's smoke suite and no-op bench gave way to real ones.
- **Benches**: `tests/mathx.bcyr` times the primitives. The host was busy, so the figures are upper values. Recording them
  showed that `bench-history.sh` dropped every bench over 100 ns; it now refuses to record unless every bench is read.

### M0 part 4, 2026-12-18

- **`scripts/gates.sh`** runs every gate on three targets, and CI runs it whole. The read-only Python checks and the Fortran
  comparison run beside the toolchain's chain, and everything is joined before the benches. It verifies and never repairs.
  A full run takes about 3 minutes here. Its own test: nine faults planted in a copy (an edited `rust-old/`, a wrong model
  digit, a stale bundle, a warning in a suite, output that differs on one target, and so on) were each named, two digest
  faults were refused, and a tampered `lib/` file and a stale generated file each stopped the run and were left as they were.
- **`surface_parity.py`**: 1.1.0's public surface is 344 items under D4's names. The 31 public constants are carried, and
  `From<std::io::Error>` has its ADR 002 row. A module's items fall due when it joins `LANDED` in
  `scripts/oracle/milestones.py`.
- **`rust_test_ledger.py`**: 212 tests, 0 ported. It settled how `sse.rs`'s 76 tests split over M3–M6 (39, 3, 12 and 22),
  and moved two functions with them: `mc_fraction_tms` to M4 and `timescales` to M5, by what they call.
- **`upstream_ledger.py`**: no draft is needed. L1, the array field, is already a cyrius proposal, picked for 6.7.22 on
  2026-12-18, and P1's named fields do not need it. L2 and L3 are still open upstream.
- **On CI three checks are SKIPped or unverified, by name**: the Fortran comparison (no gfortran), serde_json's recorded
  text (no ../bayan) and the upstream requests (no ../cyrius). The workflow has not run on GitHub yet.

### M0 part 3, 2026-12-18

- **The SSE model** (`scripts/oracle/model/`): 1.1.0's five SSE files in Python, under their Rust names. `model_check.py`
  compares each of 116 functions with its Rust twin (the same float literals, the same number of calls to each function).
- **Hurley's Fortran** (`scripts/oracle/fortran/`): fetched at pinned commits and hashes, never committed, and built twice:
  as it is, and without its three 100 M☉ rules for the rows from there up.
- **`sse_ref.py`** compares the model, the model on glibc's rounding, and the Fortran. The plan's `libm_model.py` is the
  `"libm"` backend of `model/num.py`, so there is no separate file.
- **P3–P6 pass** ([port-parity.md](port-parity.md)), and P2 was rerun with 544,284 arguments logged from SSE:
  - P4: correct rounding changes no stellar type and moves no value by more than 5.7e-8; every pinned row holds.
  - P6: the model and the Fortran agree on type in all 2,160 grid rows.
  - P5: expect SSE at about 7–10 times 1.1.0's time.
  - P3: all 26 types' documents come back byte for byte.
- **Three corrections to what was written down**: both pinned tests compare at 1e-9, not one at 1e-10; `Cargo.lock` was
  never tracked; and 1.1.0 also leaves out a third 100 M☉ rule of Hurley's, following COSMIC, which its notes do not say.

### M0 part 2, 2026-12-18

- **The spec's record** (D12): 164 facts (172 since part 4) read from `rust-old/` by a tokenizer and item parser (`rustsrc.py`). Its counts
  equal the plan's separate `grep` survey: 147 consts (31 public), 108 public functions, 14 public structs, 13 public
  enums, 26 serde types, 230 `powf`, 64 `powi`, 16 events, 211 `#[test]`s and 57 benches. The record also holds each Rust
  file's sha256, so an edit to `rust-old/` fails `spec_facts.py --check`.
- **Generated code**: `src/constants.cyr` and `src/sse_data.cyr` (every const of the spec but thirteen, which
  `gen.py` names with a reason), and the first `[lib]`, `dist/tara.cyr`.
- **The golden corpus**: `constants`, 630 rows, replayed bit for bit by `tests/parity.tcyr`. CI writes the corpus before
  it runs the tests.
- **Literals** (D19): `scripts/literals.py` holds every float literal in `src/` to the spec's values. No hand-written
  module exists yet, so its per-function check has run only on its self-test.
- **P1, P2 and P7 pass** ([port-parity.md](port-parity.md)). P1 settled D19's layout: named fields.

### M0 part 1, 2026-12-18

- **Step 0, the freeze**
  - 1.1.0 is on crates.io (created 2026-12-12T00:12:41Z); its CHANGELOG entry is dated. kiran 1.0.0 is still the only
    reverse dependency.
  - The zugot recipe (`marketplace/tara.cyml`) moved from 1.0.0 to 1.1.0, with the tag tarball's sha256
    `7b36f3d2079ea740eed02df3364ad8426d97da365793c698adf5e372adda8f2c`. Uncommitted in that repo.
  - The 2026-12-11T23:08:14Z record (57 benches) is the Rust column of
    [`benchmarks-rust-v-cyrius.md`](../benchmarks-rust-v-cyrius.md).
- **Step 1, the scaffold**
  - `cargo clean` removed 2.6 GB of build output, then `cyrius port .` ran at 6.7.21. `BENCHMARKS.md`,
    `scripts/bench-history.sh` and `scripts/version-bump.sh` were moved by hand.
  - `rust-old/` was compared with git: all 36 moved files equal HEAD's, and the 26 files of `src/`, `benches/`, `tests/`,
    `examples/` and `Cargo.toml` equal the tag's.
  - `rust-old/Cargo.lock` is not in git, and never was: it is only on this host. ADR 004 records the versions that
    define 1.x's JSON bytes.
- **Step 2, repairs**
  - 6.7.21 overwrote no project document, as its changelog says. It did add an ignore exception that would have tracked
    `rust-old/Cargo.lock`, against §5 step 1; `.gitignore` drops it.
  - vidya's `ecosystem.cyml` lists tara among the ports in progress. Uncommitted in that repo.
- **Step 3, the manifest**
  - `[deps] stdlib` holds only what the scaffold calls. The leaves the plan names join with their first caller.
  - `[lib]` is added with the first module (part 2's generated constants), so the plan's step 6 build of an empty `[lib]`
    does not apply.
- **An early look at the pin** (a scratch project, not kept; it does not replace P2): all the plan's stdlib leaves build
  together at 6.7.21, and six values of ganita's correctly rounded tier (`exp`, `expm1`, `ln`, `log10`, two `pow`) equal
  MPFR's bits on x86_64 ELF, aarch64 (qemu) and PE (wine).

## Toolchain

- **Cyrius pin**: 6.7.24 (`cyrius.cyml` `[package].cyrius`)
- **Reference tooling** (`scripts/oracle/`): Python 3 and MPFR 4.2.2 through ctypes; gfortran 16.2.1 for SSE. No Rust.

## Source

- **Rust spec**: 8,931 lines at `rust-old/`, of which 4,459 are library code. Frozen.
- **Cyrius port**: `mathx`, `owned`, `logging`, `error`, `json`, `star`, `classification`, `luminosity`, `atmosphere`, `spectral`, `bridge`,
  `nucleosynthesis`, `evolution`, `sse_ms`, `sse_giant`, `sse_track`, `sse_types`, `sse_hrdiag`, `sse_evolv`,
  `sse_model`, `sse`, `soorat`, and the generated constants and SSE tables; the scaffold
  binary.

## Tests

Nineteen suites: `constants`, `foundation`, `buffers` (on the bundle, with the nuclear bridge), `star`, `luminosity`, `atmosphere` (with the bridges), `spectral`, `evolution` (with
nucleosynthesis), `sse_ms`, `sse`, `sse_evolve`, `sse_winds`, `soorat`, `integration` (on the bundle), `optics`, `thermal` and `nuclear` (on the bundle and prakash, ushma or kimiya), `logging`, and `parity`.
The last five replay the golden corpus (1,716, 1,617, 864, 446 and 136,470 rows). Two
fuzz harnesses. The Rust test ledger is complete: 212 of 212 (200 unit, 11 integration, 1 doc).

## Dependencies

The core, stdlib only: string, fmt, alloc, vec, str, syscalls, io, math, ganita (1.5.1), bayan (1.11.7), freelist, sakshi; for tests, assert and bench. The optics bridge: prakash
2.16.0. The thermal bridge: ushma 2.1.0, and hisab 3.6.0 with it. The nuclear bridge: kimiya 2.1.0, and the same hisab.

## Consumers

No Cyrius consumer waits on the port. kiran 1.0.0 (Rust) stays on crates.io 1.x.

## After the release

Checked on the published 2.0.0, 2026-12-18:

- The release run and CI passed. The four files match `SHA256SUMS`, and `tara.cyr` is the committed `dist/tara.cyr`.
- A new project that takes the tag from GitHub, as the migration guide says, builds and gives the guide's 5,753 K.
- The zugot recipe is at 2.0.0 and takes the release's tarball (sha256 `6c72b442…`). Its steps pass on that tarball with no network and
  rebuild the same bundle; `takumi validate` and zugot's validator accept it.
- tara is a Cyrius library in `agnosticos/docs/applications/libs/` (5d89d48) and `vidya/content/cyrius/ecosystem.cyml` (6320960). The
  recipe is zugot's 48900a8.

## The post-release audit, 2026-12-18

An audit of 2.0.0 (cbf3368): the source against 1.1.0's text, memory, hostile input, speed and the documents. All gates passed before it
and after it.

**Found, and fixed in 2.0.1**:

1. `tara_evolution_track_new` took a label length of -1 and reported success, against ADR 002 row 23. It is
   `TARA_ERR_INVALID_PARAMETER` now, with a test in `tests/soorat.tcyr`.
2. The architecture page said that tara is mid-port.
3. Two holes in the checks, with no defect behind either. Evolution had never been compared with the model on options that are
   negative, NaN or infinite: 240 golden rows now are. The fuzzers read 3 of the 26 JSON types: `tests/readers.fcyr` reads them all.
4. An integer power cost as much as a general one. `_tara_powi` works x³ to x⁴⁰ out in integers, about ten times faster and to the same
   bits: 431,478 arguments against MPFR on each target, and 400,000 against ganita's `pow` in `tests/foundation.tcyr`. Evolution with
   winds takes about a sixth less time ([benchmarks](../benchmarks-rust-v-cyrius.md)). 2.0.0's golden rows are all unchanged.

**Looked for, and not found**:

- A wrong bit: 135,972 golden rows from new random seeds and 4,000 stars with odd options all match the model, with and without
  bounds checks.
- A leak, an overrun or a half-written result: over 800,000 damaged documents for the 26 readers. The stdlib's heap, which never
  frees, does not grow in any function tried.
- Input that costs more than its length: twelve kinds of hostile document of up to 5 MB are read in linear time, at most about 70 ns a
  byte, and nesting is refused at once. The worst took some 35 times the document's size in memory.
- Shared state: 8 threads at once give what one gives, in 40 runs.
- A NaN from ordinary input: none in 39,970 rows of positive, finite numbers, but at values like 10³⁰⁰ and 5 × 10⁻³²⁴, as in 1.1.0.

**Planted faults**: 18 kinds, in the new code and beside it. The first run missed two. One showed a hole in a test, now closed. The other
was a bit too rarely needed for a test to show, and the code no longer needs it.

**For the maintainer**: three in four `pow` calls of a late-phase evolution repeat a recent one, and keeping their results would be worth
more than the powers were. It needs a decision on where the cache lives: in the run itself, since [2.1.1](#211-faster-winds-2026-12-18).

**`rust-old/` can be deleted.** A copy without it passes all gates: every tool reads `spec_facts.txt`, and `spec_facts.py --check` then
says that there is no text to compare. 36 of its 37 tracked files are in the tag `1.1.0`, byte for byte, and the other is the port's own
line count. `Cargo.lock` is in no commit, and the versions that matter are in ADR 004. Afterwards these still speak of the folder:
`CLAUDE.md`, `CONTRIBUTING.md`, `.gitignore`, the getting-started guide, the architecture page, the benchmarks page,
`scripts/oracle/README.md` and this file.

## 2.1.0

The maintainer accepted the scope on 2026-12-18 ("Accept all"), and that a bug found in prakash, ushma or kimiya on the way is fixed there, as a
version patch.

### The optics bridge, 2026-12-18

- **`src/optics.cyr`** ([ADR 007](../adr/007-optics-bridge.md)): five functions on prakash's CIE 1931 observer, in a bundle of their own. The model
  came first (`scripts/oracle/model/optics.py`), and 1,716 golden rows put temperatures on every edge of the bridge's rules.
- **Against published values**: illuminant A's chromaticity, the Planckian locus at 6,500 K, sunlight at 1 au.
- **prakash's table had a wrong cell**, and its other tables two more ([port-parity.md](port-parity.md)). prakash 2.15.3 corrects them,
  and tara stands on it.
- **A refused table** is `TARA_ERR_OUT_OF_MEMORY`, or a NaN from a function that answers with a number. After the first call nothing allocates.
- **The tooling** knows bridges now: `scripts/literals.py` holds one's numbers to its model, the gates check every bundle and resolve every feature
  with `--locked`, and a release publishes them all.
- **Planted faults**: 21. One was missed: it needs a colour to be just 0.0031308, and no star's is.

### The thermal bridge, 2026-12-18

- **`src/thermal.cyr`** ([ADR 008](../adr/008-thermal-bridge.md)): four functions on ushma's Boltzmann factor and its partition function of a free
  particle. 1,617 golden rows, among them every special value in every argument.
- **Against Carroll & Ostlie's worked examples**: half of hydrogen ionised near 9,600 K at 20 Pa, the Sun's 918 calcium ions to an atom, and
  the Balmer lines strongest at 9,870 K. ushma needed no change.
- **The gates let off only hisab's two names now.** They had let off any warning of a vendored file. hisab can drop its two only when its own
  pin reaches the stdlib that has them, which every consumer on an older toolchain would feel.
- **Planted faults**: 21. One was missed, and changes nothing: the bridge refuses bad input before ushma can.

### The nuclear bridge, 2026-12-18

- **`src/nuclear.cyr`** ([ADR 009](../adr/009-nuclear-bridge.md)): four functions on kimiya's atomic weights, hydrogen lines, reaction energy and decay
  chain. 864 golden rows.
- **Against published values**: NIST's H-alpha to H-delta within 0.015 nm, Carroll & Ostlie's 1.30 and 0.62 for the Sun's mixture, and the power of
  nickel within 2 % of Nadyozhin's (1994) at every day to 400.
- **kimiya had two wrong atomic weights**, helium's and beryllium's ([port-parity.md](port-parity.md)). kimiya 2.0.3 corrects them,
  and tara stands on it. 31 golden rows followed, all of them mean molecular weights of mixtures with helium or beryllium.
- **Planted faults**: 31. Two showed gaps in the suite, which are closed. Four changed nothing, because kimiya refuses the same input; those
  repeated checks are gone.

## 2.1.1: faster winds, 2026-12-18

A run worked out most of `star.f` again at each step, though its answer follows from the initial mass, and from the giant branch on that stays
what it was. What is kept now, each with what it was worked out for (`TaraSseVars`, `src/sse_evolv.cyr`):

- **The track.** `star.f` is in three parts: up to the giant branch's base, past it, and the nuclear time, the only one that the current mass
  decides. A main-sequence star makes the first alone. The Sun followed to a white dwarf made 1,394 whole tracks, and makes 26.
- **The shape of the main sequence**, for its mass; the gap's two numbers; and the core's light, which a trial step and the step itself share.
- **The latest powers**, 128 of them, for the fits that take the coefficients. The table is the run's: it has a copy of the model's coefficients
  that points to it. A model is never written to, and a test holds it to that.
- **Cheaper ways to the same bits**: whole exponents go to `_tara_powi`, 1/2 to the square root and -1 to a division, the envelope's weight is
  not worked out where it is held at 1.2 or 5, and a core's light no longer needs a whole helium star's track.

Checked by:

- every golden row, the digests of whole trajectories among them, on three targets;
- 40,000 random stars followed by 2.1.0 and by this, 19,259,090 steps: the same bits in all eleven numbers of each;
- two new test groups, which hold each kept value to one worked out afresh over 6,000 changes of type and mass;
- 32 planted faults. One was missed: a core kept for another initial mass. The test sees it now.

The figures are in [the benchmarks](../benchmarks-rust-v-cyrius.md#faster-winds-211).

## 2.2.0: cyrius 6.7.24, 2026-12-24

- **The golden corpus** has the same 141,113 rows, and 187 of them changed: all of `tara_nuclear_mean_molecular_weight`, all by kimiya 2.1.0's atomic weights,
  which were compared with the CIAAW's table once more ([port-parity.md](port-parity.md)). No other row moved, on any target.
- **The optics bridge's table** ([ADR 007](../adr/007-optics-bridge.md)) was lost with an allocation scope, and is copied to static memory now. The table is
  looked at before the copy is kept, and a lost one is made again: the program may have called prakash first, and lost the table since to an `alloc_reset` or an
  arena's reset. Of 15 faults planted in this code, `tests/optics.tcyr` catches all. Nothing else here keeps memory of the caller's: `tests/thermal.tcyr` and
  `tests/nuclear.tcyr` hold the other two bridges to no `alloc` at all.
- **Threads that make the bridge's first call together on a lost table** could be told `TARA_ERR_OUT_OF_MEMORY` with memory to spare, for the reason in
  ADR 007, until the bridge asked prakash again. Four threads on x86_64, 200,000 rounds at each of six spacings of their starts: 755 of 4,800,000 calls
  when prakash was asked once, and none of 4,800,000 now. No answer was wrong in either. `tests/optics.tcyr` needs no threads for this: an allocator that
  refuses at first makes prakash answer 0 the same way. It catches all of 11 faults planted in the asking.
- **Upstream** (plan §10): inline array fields, f32 returns and `#inline` with pointers have shipped, and none is needed: the layout and the signatures of 2.0.0 stay.
  `#inline` on the eight small functions of `mathx.cyr` was tried, and SSE's benches were no faster. ganita's `pow` of a signalling NaN is right, and
  `cr_verify.py` holds it to that.
- **`upstream_ledger.py`** reads `../cyrius`, which a CI runner has not, so a row that cyrius has closed fails the gates on the maintainer's machine alone.
- **Windows of the roadmap** moved up by one, because an answer that changes takes a minor version.

## Next

2.3.x: the convective envelope and spin. The [roadmap](roadmap.md) has the open work only since 2026-12-19, in release windows from 2.3.x
to 2.14.x; what was 3.x is in them, because none of it breaks 2.x. The zugot recipe is at 2.1.2 since 2026-12-21 (2.2.0 waits for its tarball's sha256), and builds with `cyrius distlib` without `--all` (ADR 006).

Upkeep with no date (`rust-old/`, the crates.io notice) is in the roadmap too.
