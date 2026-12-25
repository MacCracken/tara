# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/).

## [2.2.0] — 2026-12-24

tara is on cyrius 6.7.24, and its three bridges on the releases of prakash, ushma and kimiya that were built for it. One answer changes:
the mean molecular weight of a gas follows kimiya's better atomic weights.

### Changed

- **`tara_nuclear_mean_molecular_weight` stands on atomic weights with more digits.** For the 70 elements whose standard atomic weight is one value,
  kimiya 2.1.0 has it as the CIAAW prints it (Standard Atomic Weights 2024). 2.0.3 had 35 of them rounded further: helium is 4.002602 for 4.0026,
  fluorine 18.998403162 for 18.998. For 14 others, hydrogen, carbon, nitrogen and oxygen among them, the CIAAW prints an interval, and kimiya keeps the
  one value it had. A weight moves by at most 21.2 parts per million, and the Sun's neutral mixture by 5 in 100 million. 187 of the function's 414
  golden rows follow, and no other row of the corpus changes. A program that pins such a number pins it anew.
- **The pin is cyrius 6.7.24** (6.7.21), with ganita 1.5.1 and bayan 1.11.7. The bridges stand on prakash 2.16.0 (2.15.3), ushma 2.1.0 (2.0.1),
  kimiya 2.1.0 (2.0.3) and hisab 3.6.0 (3.4.1). A program with a bridge takes these tags together with cyrius 6.7.24. The core alone still builds
  with 6.7.21.
- **What the move brings to a program with ushma or kimiya**: the compiler no longer warns twice about names of hisab's, and an older sakshi no longer
  takes the place of the stdlib's.
- **About a third less time** for whatever calls `exp`, `ln`, `log10` or `pow`, built by 6.7.24: the Sun followed with winds to a white dwarf goes from 5.6
  to 3.8 ms, and a star's colour by the observer from 13.9 to 9.9 µs. 2.1.2 and this version ran in turn on the same loaded host
  ([benchmarks](docs/benchmarks-rust-v-cyrius.md#cyrius-6724-220)).
- `LICENSE` is the whole text of the GNU General Public License, version 3, as gnu.org publishes it. It was a link to it. tara's license is what it was,
  GPL-3.0-only.

### Fixed

- **The optics bridge gave wrong colours after a program gave back the memory of the observer's table.** prakash makes the CIE observer's table with
  `alloc`, once, and the bridge read it there each time. Made inside an allocation scope (`alloc_push`), the table went with the scope: when other data had
  taken its place, the Sun came out black. After an `alloc_reset` the same happened unless the program called `prakash_reset_caches`, as the guide said.
  The bridge keeps a copy of its own now, and needs no such call. It checks the table before it keeps the copy, and has prakash make a lost one again,
  so it is right too when the program itself had prakash make the table and lost it to an `alloc_reset` or an arena's reset before its first call here.
  Several threads may make that first call together: the bridge asks prakash for the table up to eight times before it says that memory ran out, because
  one thread's `prakash_reset_caches` can make prakash answer another with nothing. prakash's own functions need `prakash_reset_caches` as before. One case
  is left to the program, and [the guide](docs/guides/bridges.md#optics) says what to do: a table whose memory went back to the system, which the bridge
  cannot look at without a crash.
- The correctly rounded `pow` under tara's formulas gives a quiet NaN for a signalling one to the power 0, and for 1 to the power of one (ganita 1.5.1). It
  gave 1. Nothing in tara makes a signalling NaN, and JSON cannot carry one.

### Development

- `scripts/oracle/cr_verify.py` asks each correctly rounded function for a quiet NaN where the argument is a signalling one, on every target. It only
  printed what it got.
- `tests/optics.tcyr` makes the program's first calls without memory, then inside a scope that ends. Then it calls prakash first and loses the table before
  the bridge's first call: to an `alloc_reset`, to a scope, and by one bit of each of its 243 numbers in turn. An allocator that refuses at first holds the
  bridge to asking eight times and no more. `tests/nuclear.tcyr` holds six elements to the weights that the CIAAW prints.
- The gates let off no warning of the compiler's any more: hisab's two were the last. Three of `cyrius lint`'s stay let off, for three lines in
  `scripts/probes/p1_lang.cyr` that spell very small and very large numbers in full.
- The examples' number formats are the stdlib's `float_text`, in place of 130 lines of their own. They print the same.
- CI and the release download the toolchain's installer to a file, with retries, and then run it. A download cut short used to run as far as it had come.

## [2.1.2] — 2026-12-21

One repair, of a fault that every Cyrius release up to 2.1.1 has. The Rust crate does not.

### Security

- **A heap overflow.** A `TaraBuf` that had held a text, and was then given to a function that fills it with states or numbers, was written past the end of
  its block. Its capacity counted elements and not bytes, so a block of 32 bytes of text was taken to have room for 32 states of 64 bytes each.
  `tara_luminosity_class_to_json` and then `tara_sse_model_evolve_track`, with one buffer and four ages, writes 256 bytes into 32. A buffer that then had to
  grow was also read past its end. The capacity is in bytes now.
  - **What reaches it**: any `tara_*_to_json`, `tara_error_display`, `tara_spectral_class_display` or `tara_format_classification`, and then, with the same
    buffer, `tara_sse_model_evolve_track` or, since 2.1.0, `tara_nuclear_hydrogen_lines`. Lines and then a track do it too. Setting the buffer's `len` to 0 between
    the two does not help; `tara_buf_drop` does. A buffer that is used for one kind of thing alone was never at fault, and neither were the records that own
    memory.
  - **Until you have 2.1.2**, give each kind of thing its own new buffer.

### Changed

- `cap`, the third word of a `TaraBuf`, is the bytes of its block. A program may read `ptr` and `len`, which are as they were.

### Added

- `tests/buffers.tcyr`: one buffer through all 32 public functions that fill one, the nuclear bridge's too, each after every other.

## [2.1.1] — 2026-12-19

### Changed

- **A star followed with winds is worked out 3 to 6 times faster, with every result the same to the bit.** The Sun followed to a white dwarf goes
  from 16.5 to 4.3 ms, forty ages of it from 17.6 to 3.9, and the Sun of today, with a `TaraSseModel` at hand, from 188 to 31 µs. 2.1.0 and this
  version ran in turn on the same loaded host ([benchmarks](docs/benchmarks-rust-v-cyrius.md#faster-winds-211)).
  - A run now keeps what does not change from one step to the next: most of `star.f`, which the initial mass decides; the shape of the main
    sequence; the core's light between a trial step and the step itself; and its latest powers, in a small table of its own. A
    `TaraSseModel` is still only read, so threads can share one.
  - A few powers are no longer worked out at all, or by a cheaper function that rounds the same.
  - All 136,470 golden rows are unchanged, 1,346 of them trajectories, and so are the 19.3 million steps of 40,000 random stars,
    each compared with 2.1.0's in all its eleven numbers.

## [2.1.0] — 2026-12-18

Three bridges, which join tara to other AGNOS libraries. Each is a bundle of its own beside `dist/tara.cyr`. Nothing in the core changes but its
version: a program that takes `dist/tara.cyr` alone gets the same code as 2.0.1's, with no new dependency.

### Added

- **The optics bridge**, `dist/tara-optics.cyr`, on prakash 2.15.3 ([guide](docs/guides/bridges.md), ADRs 006 and 007): the CIE 1931 colour of a black
  body as XYZ, chromaticity or sRGB, its luminous efficacy, and a star's illuminance in lux. It is a bundle of its own, so the core has no new
  dependency. 1,716 golden rows, bit-identical on three targets. A call takes about 7.4 µs
  ([benchmarks](docs/benchmarks-rust-v-cyrius.md)).
- **The thermal bridge**, `dist/tara-thermal.cyr`, on ushma 2.0.1 ([guide](docs/guides/bridges.md#thermal), ADR 008): Saha's equation for any element,
  and for hydrogen its ionised share, the share of its atoms in the second level, and how much of it can absorb the Balmer lines. 1,617 golden
  rows, bit-identical on three targets. A call takes 83 to 358 ns.
- **The nuclear bridge**, `dist/tara-nuclear.cyr`, on kimiya 2.0.3 ([guide](docs/guides/bridges.md#nuclear), ADR 009): hydrogen's lines for a spectral
  profile, the mean molecular weight of a mixture for `tara_scale_height`, the energy of a hydrogen or helium burning from the masses, and
  what a supernova's nickel-56 leaves and gives off at any age. 864 golden rows, bit-identical on three targets. A series of lines takes 2.3 µs, and
  the others 28 to 275 ns.
- Three examples: `starlight`, the colours and brightness of five stars; `hydrogen_lines`, why hydrogen's lines are strongest in class A; and
  `supernova`, how the nickel of SN 1987A faded.

### Changed

- A release publishes every bundle in `dist/`, with its sidecar.

## [2.0.1] — 2026-12-18

What the post-release audit of 2.0.0 found ([state](docs/development/state.md)). No result changes: the 136,230 golden rows of 2.0.0 are the same to
the bit.

### Fixed

- `tara_evolution_track_new` refuses a negative label length with `TARA_ERR_INVALID_PARAMETER`, as the other functions do and ADR 002 row
  23 says. It reported success and made a track without a label.
- The architecture page still described the port as unfinished.

### Changed

- **Integer powers are about ten times faster.** x³ to x⁴⁰ are worked out in integers and rounded once, and only what lies too near a tie
  to call goes to ganita's `pow`. They are correctly rounded as before, at 431,478 arguments on each of three targets. x⁵ takes 14.9 ns,
  from 142. `luminosity_from_radius_temp` goes from 149 to 18 ns, `pp_chain_rate` from 152 to 27, `planck_radiance_nm` from 221 to 83
  and `pseudo_voigt_profile` from 1,332 to 404; a star followed with winds to its late phases from 8.9–13.6 ms to 7.4–11.4. These are the
  least of three runs before and after; functions without such a power also read 3 to 4 % faster, the host being quieter
  ([benchmarks](docs/benchmarks-rust-v-cyrius.md)).

### Added

- `tests/readers.fcyr`, a fuzzer of all 26 types' JSON readers: about 210,000 damaged documents, where `tests/tara.fcyr` has three types.
- 240 golden rows of evolutions with options no star has: NaN, infinite, negative and enormous coefficients.

## [2.0.0] — 2026-12-18

The port from Rust to Cyrius ([port plan](docs/development/tara-port-plan.md)). Everything 1.1.0 has is in it.

### Breaking

tara is a Cyrius library now. [The migration guide](docs/guides/migration-2.0.md) says what each part of the Rust crate became, and
[ADR 002](docs/adr/002-port-api-divergences.md) lists every difference. In short:

- It is taken as `dist/tara.cyr`, from Cyrius 6.7.21 on. Functions are `tara_*`, types `Tara*`, constants and variants `TARA_*`.
- A fallible function returns a `TARA_ERR_*` code and fills its result through a pointer. Nothing in the library aborts.
- `Vec` and `String` fields are `TaraBuf`s: a record that has one is made with its `_init` and freed with its `_drop`.
- Logging reads `TARA_LOG`, not `RUST_LOG`, and is compiled in with `-D TARA_LOGGING`.
- `Debug` text and `From<std::io::Error>` are gone.
- Results differ from 1.1.0's in their last digits, because every transcendental is correctly rounded.
- It is slower: 47 of the 57 benchmarks take 4 to 24 times 1.1.0's time ([benchmarks](docs/benchmarks-rust-v-cyrius.md)).

### Added

- **M0 part 1, the scaffold** (`cyrius port`, toolchain 6.7.21): `cyrius.cyml` and its lock, the vendored stdlib leaves in
  `lib/`, the scaffold binary and its test, bench and fuzz stubs, and Cyrius CI and release workflows.
- **M0 part 2, the oracle core** (`scripts/oracle/`, Python and MPFR): the spec's recorded facts, the generator of the
  golden corpus and of `src/constants.cyr` and `src/sse_data.cyr`, the literal checker, and the verifier of ganita's
  correctly rounded tier (2,690,357 arguments on each of three targets, all correctly rounded). `tests/parity.tcyr`
  replays the corpus, and `dist/tara.cyr` is the first bundle.
- **M0 part 3, the SSE model** (`scripts/oracle/model/`, `sse_ref.py`): 1.1.0's SSE in correctly rounded Python, checked
  against Hurley's Fortran: the same stellar type in all 2,160 rows of two grids. Correct rounding changes no stellar type
  and moves no value by more than 5.7e-8, and 1.1.0's 32 pinned SSE rows hold.
- **M1 part 1, the foundation**: `src/mathx.cyr` (correctly rounded `exp`, `expm1`, `ln`, `log10`, `pow` and `powi`, and
  Rust's `max` / `min` / `clamp`), `src/owned.cyr` (`TaraBuf`, owned growable memory) and `src/error.cyr` (`TARA_ERR_*`
  codes and `TaraError`, with 1.1.0's Display text byte for byte). The golden corpus has 5,934 rows, and the first 4 of
  1.1.0's 212 tests are ported.
- **M1 part 2, the foundation's rest**: `src/json.cyr`, the parts of every JSON codec, and `TaraError`'s; and
  `src/logging.cyr`, 1.1.0's log events under `-D TARA_LOGGING`, with `tara_log_init` and `tara_log_init_dev` reading
  `TARA_LOG`. The JSON reader follows serde_json's rules (2,219 golden rows) and reads every float exactly, where 1.1.0 read
  back 1 in 9 of its own values 1 ulp off. `tests/tara.fcyr` fuzzes both readers. 6 of 1.1.0's 212 tests are accounted for.
- **M2, the closed-form physics**: `star`, `classification`, `luminosity`, `atmosphere`, `spectral`, `bridge`,
  `nucleosynthesis` and `evolution`, each bit-identical to the accurate model over 21,748 golden rows in all, with their log
  events and JSON. 104 of 1.1.0's 212 tests are accounted for, and 28 of its 57 benches have their twins in
  `docs/benchmarks-rust-v-cyrius.md`.
- **M3, SSE's main sequence**: `src/sse_ms.cyr`, the sixteen public functions of the fits by Tout et al. (1996) and Hurley, Pols
  & Tout (2000) from the zero-age main sequence to the base of the giant branch, bit-identical to the accurate model.
- **M4, SSE's giant branch and timescales**: `src/sse_giant.cyr` (Hurley's `zcnsts.f` and `zfuncs.f`), `src/sse_track.cyr` (his
  `star.f`) and `src/sse.cyr`, with the four public functions of the Hertzsprung gap and the giant branch. M3 and M4 have
  58,824 golden rows. 146 of 1.1.0's 212 tests are accounted for, and 41 of its 57 benches have their twins.
- **M5, evolution at constant mass**: `tara_sse_evolve_with` and `tara_sse_evolve_helium_star_with` without winds, from the
  main sequence to white dwarfs, neutron stars and black holes, and `tara_sse_timescales` (`src/sse_hrdiag.cyr`, Hurley's
  `hrdiag.f`). `src/sse_types.cyr` has the options, the states and the five enums, with their JSON, 1.0's state documents
  included. 33,002 more golden rows, all bit-identical. 158 of 1.1.0's 212 tests are accounted for, and 44 of its 57 benches
  have their twins.
- **M6, evolution with winds**: `tara_sse_evolve` and `tara_sse_evolve_helium_star`, with winds by default, follow a star step by
  step as Hurley's `evolv1.f`, `mlwind.f` and `deltat.f` do (`src/sse_evolv.cyr`). `TaraSseModel` (`src/sse_model.cyr`) keeps
  the coefficients of a metallicity, and `tara_sse_model_evolve_track` looks at one star at many ages. 1,233 trajectories of
  334,740 steps are bit-identical to the accurate model in every field of every step. 180 of 1.1.0's 212 tests are accounted
  for, and 53 of its 57 benches have their twins. A star followed to its late phases takes about 10 to 16 ms, where 1.1.0 took
  0.8 to 1.7 ([benchmarks](docs/benchmarks-rust-v-cyrius.md)).
- **M7, what soorat draws**: `src/soorat.cyr`, the five visualization structs with their makers and JSON, and the colours and B-V
  of temperatures, in the core bundle (D5). 1,281 golden rows, all bit-identical. With it every public item of 1.1.0 has
  its counterpart (360 of 360), and each of its 57 benches a twin; 200 of its 212 tests are accounted for, and the other 12 are
  the integration and documentation tests of M8.
- **M8, the release's parts**: 1.1.0's integration tests and its documentation's example, run on the bundle as a consumer takes it
  (`tests/integration.tcyr`), which accounts for all 212 of its tests; its three examples (`docs/examples/`), whose output the gates
  compare with the accurate model's on three targets; and the migration guide.
- **M0 part 4, the gates** (`scripts/gates.sh`, which CI runs whole): the reference checks, the bundle, the suites and the
  probes on three targets, hygiene, and three ledgers: `surface_parity.py` (344 public items of 1.1.0),
  `rust_test_ledger.py` (its 212 tests) and `upstream_ledger.py`. `scripts/bench-history.sh` records the Cyrius benches.
- ADRs 001–005: the port and its decisions, the divergence register, correct rounding, JSON compatibility, and SSE's
  references.
- `docs/benchmarks-rust-v-cyrius.md`, holding 1.1.0's recorded 57 benchmarks as the Rust column.

### Fixed

- **A light helium star stays a white dwarf.** Without winds, 1.1.0 turns a naked helium star below about 0.32 solar masses into a
  helium white dwarf, as it should, and then back into a burning star once the helium main sequence it never had would have
  ended: at 0.3 solar masses its luminosity jumps 600-fold at 1.42 billion years. The port keeps the white dwarf, as SSE does
  (ADR 002 row 20).

### Changed

- A release publishes the source tarball, the bundle with the stdlib modules it needs, and their checksums.
- The Rust 1.1.0 crate moved to `rust-old/`, unchanged. It is the port's functional spec, read as text and never built.
- `CLAUDE.md`, the README, the roadmap and the architecture overview describe the port; the roadmap's backlog is ordered
  by 2.x release.

## [1.1.0] — 2026-12-12

Final Rust release: Tara is being ported to Cyrius. The remaining roadmap items move to the port's backlog.

### Added

- **Complete SSE single-star evolution with stellar winds.** `sse::evolve` now follows a star from the ZAMS to its remnant, through every Hurley, Pols & Tout (2000) stellar type, losing mass to SSE's winds along the way. It is a line-by-line port of Hurley's `star.f`, `hrdiag.f`, `mlwind.f`, `deltat.f` and `evolv1.f`, plus the giant-branch parts of `zcnsts.f` and `zfuncs.f`. New submodules `sse::{tables, giant, track, hrdiag, evolv}` (private) keep the Fortran's 1-based array numbering so they can be checked against the source. Coverage:
  - Giant branch: luminosity from the SSE age–luminosity relation (`lgbtf`) with GB timescales, replacing the 1.0.x power-law placeholder.
  - Core helium burning: L_HeI, L_ZAHB, R_ZAHB, R_min, low-mass horizontal branch, intermediate-mass blue loops and high-mass blue-then-red phases (`tblf`).
  - Early and thermally pulsing AGB, with the second dredge-up at the first thermal pulse and an approximate third dredge-up.
  - Naked helium stars (types 7–9) and the helium white dwarfs, CO/ONe white dwarfs, neutron stars, black holes and massless remnants that follow.
  - Core-mass growth on the HG, GB, CHeB and AGB. M_c,BGB comes from `mcheif`/`mcagbf` above M_HeF, which replaces the 1.0.1 approximation.
  - HG radius above M_FGB from R_min and the blue-loop blend.
  - SSE's small-envelope perturbation of L and R near the end of giant phases.
  - Stellar winds (`mlwind`):
    - Reimers on the giant branches (η = 0.5).
    - Vassiliadis & Wood (1993) on the AGB.
    - Nieuwenhuijzen & de Jager (1990) above 4000 L☉.
    - Reduced Wolf-Rayet-like winds for small hydrogen envelopes.
    - Helium-star winds.
    - LBV mass loss beyond the Humphreys–Davidson limit.
  - Main-sequence rejuvenation as stars lose mass, and SSE's time-step control (`deltat`, 10% radius limit).
  - At solar metallicity, 1–5 M☉ stars end as 0.52–1.0 M☉ CO white dwarfs, 8 M☉ as an ONe white dwarf, 12–20 M☉ as neutron stars and 30–150 M☉ as 7–17 M☉ black holes.
- `sse::StellarType`: Hurley's 16 types (`kw` 0–15), with `kw()`, `from_kw()` and `phase()`.
- `sse::SseOptions` for wind, remnant and cooling choices, defaulting to Hurley's `evolve.in`:
  - `reimers_eta` (0.5; 0 switches off all winds, as in SSE) and `helium_wind` (0.5).
  - `SseOptions::without_winds()` and `has_winds()`.
  - `WhiteDwarfCooling`: Mestel / modified Mestel.
  - `NsBhMass`: Hurley 2000 / Belczynski 2002.
  - `WhiteDwarfMass`: core mass / HPE95 IFMR.
  - `max_neutron_star_mass` (3 M☉).
- `sse::evolve_with`, `sse::evolve_helium_star(_with)`.
- `sse::timescales` returning `SseTimescales`: t_MS, t_BGB, t_HeI, t_BAGB, first thermal pulse, remnant formation, characteristic luminosities and core masses.
- `sse::SseModel`: computes the ~80 metallicity coefficients once and evolves many stars of that Z.
- `SseModel::evolve_track(mass, ages, options)`: samples many ages from one wind integration. It is ~11× faster than separate calls for 40 ages and agrees with them in stellar type, to ≤ 10⁻⁵ for low-mass stars and ≤ 2×10⁻³ for massive ones.
- `StellarState` gains `stellar_type`, `mass_solar` and `core_mass_solar`. They are `#[serde(default)]`, so 1.0.x JSON still deserialises.
- `SsePhase` gains `AsymptoticGiantBranch`, `NakedHelium` and `MasslessRemnant`; the enum is `#[non_exhaustive]`.
- R_TMS above 200 M☉ at Z < 0.0008 is extrapolated linearly, as in COSMIC, and floored at R_ZAMS because the extrapolated line itself turns negative near 245 M☉.

### Changed

- **`sse::evolve` now integrates SSE with winds.** 1.0.x assigned WD/NS/BH from fixed initial-mass thresholds and used a placeholder giant branch. Calls past the main sequence are now time-stepped and correspondingly slower (see Performance).
- `SseOptions::without_winds()` keeps the initial mass until the remnant forms and evaluates the age analytically, with no time-stepping. At constant mass, AGB cores grow to min(M, M_c,max):
  - Stars above ~1.44 M☉ end in supernovae, and those with M_c,BAGB < 1.6 M☉ leave massless remnants.
  - AGB white dwarfs carry the full core mass. `WhiteDwarfMass::Hpe1995` gives empirical masses.
- `sse::hg_luminosity`, `hg_radius` and `rgb_luminosity` now use the SSE formulas: L_HeI and the R_min blend above M_FGB, and `lgbtf` on the giant branch.
- `sse::tms_radius` now matches SSE exactly up to 200 M☉: the two extra R_ZAMS floors from 1.0.x are removed. Their effect was ≤ 9×10⁻⁶.
- `sse::mc_fraction_tms` shares the `mctmsf` implementation; its output is unchanged.
- The 1.0.1 giant-branch coefficient arrays are now derived from the single `xg` table instead of being repeated.

### Verification

The port was checked against an independent line-by-line Python transcription of Hurley's SSE (`zcnsts.f`, `zfuncs.f`, `star.f`, `hrdiag.f`, `evolv1.f`). That transcription was in turn checked against an interpreter that runs the original Fortran source text.

- **Coefficients and functions:** every `zpars` value at 7 metallicities, every `star()` timescale, luminosity and GB parameter for 210 stars and 84 helium stars, and ~30 zfuncs agree to ≤ 6×10⁻¹⁶ relative. The one exception is the R_TMS floor described above.
- **With winds:** compared against SSE's `evolv1` + `mlwind` at 1,056 target ages (Z ∈ {10⁻⁴, 10⁻³, 0.02, 0.03}, M = 0.5–150 M☉, every phase and remnant), each from a fresh ZAMS run.
  - Every row has the same stellar type.
  - 1,008 rows agree in M, M_c, L and R to ≤ 10⁻¹², and the other 48 to ≤ 8×10⁻¹⁰. That residue is integer-power rounding amplified near the end of the TP-AGB.
  - The port reproduces SSE step for step, including the trial `hrdiag` calls of its time-step control.
  - 16 rows, one or more per stellar type, are pinned as regression tests (`evolve_with_winds_matches_sse_reference`).
- **Constant mass (analytic path):** compared against SSE's own time-stepped `evolv1` at 966 target ages spanning every phase (Z ∈ {10⁻⁴, 10⁻³, 0.02, 0.03}, M = 0.5–250 M☉). 823 rows agree in type, M, M_c, L and R to 10⁻⁹.
  - Most of the rest are `evolv1` time-step artefacts that the stateless evaluator does not reproduce. `evolv1` forms remnants at the end of a step rather than at the exact moment, which shifts white-dwarf and neutron-star cooling ages by ~0.01 Myr. It also resets the age at core-helium-burning entry for low-mass stars, and maps the age at the helium-star transition from the step time. Re-evaluating at the step-shifted ages reproduces those rows to ~10⁻⁹.
  - The remainder are two deliberate differences: massless remnants report M_c = 0 (SSE leaves 1.44), and the R_TMS floor at 250 M☉, Z = 10⁻⁴, where SSE gives a negative radius.
- 16 of the matching rows are pinned as regression tests (`evolve_matches_sse_reference`), covering the GB, low-, intermediate- and high-mass CHeB, EAGB, TP-AGB, HG, neutron stars and black holes.

### Performance

`sse::evolve` now does far more work than 1.0.x, which looked up placeholder phases. Absolute timings on the development machine varied by up to ~1.7× between runs on the day (an unchanged control function was stable, but whole runs shifted), so ranges are given. Each ratio comes from a same-binary A/B against the published `tara` 1.0.0 (rustc 1.100.1, criterion 0.8.2).

| Benchmark | 1.0.0 | 1.1.0 | Note |
|---|---:|---:|---|
| `sse::evolve`, main sequence (winds) | 0.5–0.6 µs | 12–19 µs | ×19: time-stepped from the ZAMS |
| `sse::evolve`, giant branch (winds) | 0.3 µs | 80–125 µs | |
| `sse::evolve`, core He burning / TP-AGB (winds) | 0.3 µs | 0.8–1.7 ms | ~10³ steps; ~1.4 µs per step |
| `sse::evolve`, white dwarf at 20 Gyr (winds) | 0.5 µs | 1.3–2.0 ms | |
| `SseModel::evolve_track`, 40 ages to 20 Gyr (winds) | — | 1.5 ms | one integration: ≈ one late-phase `evolve` |
| `sse::evolve_with`, constant mass, MS / giant | 0.3–0.6 µs | 1.9–5 µs | ~1.6 µs builds the metallicity coefficients |
| `SseModel::evolve_with`, constant mass, MS | 0.5 µs | 0.5 µs | coefficients reused; MS fast path |
| `sse::ms_properties` | 0.46 µs | 0.47 µs | unchanged (same-binary pair) |
| `sse::hg_luminosity` / `rgb_luminosity` | 0.08–0.13 µs | 2.0–3.7 µs | build the coefficients per call |

Memoising `star()` within the wind integrator cut the main-sequence call by ~23% and the white-dwarf call by ~12%, with bit-identical results.

New benchmarks:
- `sse_evolve_{core_he_burning, tp_agb, white_dwarf, helium_star}`
- `sse_evolve_constant_mass_{core_he_burning, white_dwarf}`
- `sse_timescales`, `sse_model_new`
- `sse_model_evolve_{ms, core_he_burning}`, `sse_model_evolve_track_40_ages`

## [1.0.1] — 2026-12-11

### Added

- Regression tests pinned to SSE Fortran reference values for every SSE fix.
- Tests for: Torres (2010) BC reference values, the pp solar-core calibration and pp/CNO crossover, Rayleigh–Jeans precision, exact B−V inversion, monotonic evolutionary phases, NaN/∞ rejection, and `StarBuilder` serde roundtrip.
- Full-variant serde roundtrips for `EvolutionaryPhase` and `HrRegion`.
- Benchmarks: `bolometric_correction_{cool,hot}`, `soorat_temperature_to_bv{,_hot}`, `soorat_temperature_to_rgb`, `soorat_star_viz_from_star`.

### Changed

- **MSRV raised to 1.100** (edition 2024 remains the latest edition). The toolchain is stable 1.100.1.
- Dependencies set to their latest releases: serde 1.0.230, thiserror 2.0.21, tracing 0.1.44, tracing-subscriber 0.3.23. Dev-dependencies: criterion 0.5 → 0.8.2, serde_json 1.0.157.
- Constants now cite CODATA 2022. Only `AMU` changes: 1.660 539 066 6e-27 → 1.660 539 068 92e-27 kg.
- `StarBuilder` now derives `Debug`, `Clone`, `PartialEq`, `Serialize` and `Deserialize`.
- `soorat::temperature_to_rgb` docs now credit Tanner Helland (2012); they previously credited Ballesteros. The `sse::mc_fraction_tms` and `sse::rgb_luminosity` docs now describe what the functions compute.
- CI: MSRV job on 1.100. Actions updated: `checkout` v7, `codecov-action` v7, `upload-artifact` v7, `download-artifact` v8, `action-gh-release` v3.
- Benchmarks use `std::hint::black_box` (criterion 0.8 deprecates its own). `bench-history.sh` now runs with `--all-features` so the soorat benchmarks are included, and it no longer writes an empty CSV row for each blank line of bench output. The 1.0.0 baseline run is recorded in `bench-history.csv`.

### Removed

- The unused `hisab` dependency and the never-imported optional `kimiya`, `prakash` and `ushma` dependencies, which cargo 1.100 flags as unused.
  - The `optics`, `thermal` and `nuclear` features remain as reserved no-ops, so existing feature lists still build.
  - `kimiya` 1.2 and `ushma` 1.4 alone would have required Rust 1.99.
- The redundant `package.homepage`, which cargo 1.100 lints because it equals `repository`.

### Fixed

- **Bolometric correction** (`luminosity::bolometric_correction`): the cool (log T < 3.70) branch used the hot-star coefficients and the hot (≥ 3.90) branch used them divided by 1000, giving BC_V ≈ −23 mag at 3,000 K and ≈ 0 at 30,000 K. Now uses the corrected Flower (1996) coefficients from Torres (2010, AJ 140, 1158) Table 1 at full precision (BC_V,☉ = −0.081; 30,000 K → −2.89). Also changes `StarViz::magnitude` for hot and cool stars.
- **pp-chain and CNO rates** (`nucleosynthesis::pp_chain_rate`, `cno_cycle_rate`): the T⁴ / T¹⁶·⁷ power laws reused the prefactors of the Gamow-form rates, so they were ~670× too low (0.025 instead of the documented 17 erg/g/s at the solar core). Both are now normalised to the documented solar-core calibration. The CNO/pp ratio, and so the crossover temperature, is unchanged (≈ 16 MK at X = 0.34, ≈ 20.6 MK at X = 0.70).
- **SSE main-sequence lifetime** (`sse::ms_lifetime[_myr]`): now t_MS = max(x, μ)·t_BGB as in SSE. The x ≥ 0.95 floor was missing, so the solar MS lifetime was 9.3 Gyr instead of 11.0 Gyr.
- **SSE MS luminosity and radius** (`sse::ms_luminosity`, `ms_radius`, `ms_temperature`, `ms_properties`, `evolve`, soorat `EvolutionTrack::from_sse_ms`): ported the SSE `hrdiag` MS block exactly.
  - The hook correction was never applied (τ₁ = τ₂ always): L was up to ×1.5 and R up to ×0.67 off near the end of the MS for M > M_hook.
  - The β·τ^η and β·τ¹⁰ + γ·τ⁴⁰ terms were applied only inside a late-MS window, causing errors up to ×3 and discontinuities at τ = 0.95 / 0.99.
  - Added the degenerate-radius floor for M < M_hook − 0.3.
- **SSE coefficient transcription** (verified against the COSMIC SSE Fortran across Z ∈ [10⁻⁴, 0.03], M ∈ [0.1, 100]):
  - `a81` used xr(83) as the ζ² rather than the ζ³ coefficient, and its Z > 0.01 floor was applied to `a82`.
  - The luminosity α coefficients `a37`/`a38` were missing their Z > 0.01 caps.
  - The radius α coefficients were missing the `a70 > a71` swap, which applies at solar Z.
  - `lbgb` had the `gbp(3)`/`gbp(4)` denominator terms swapped: L_BGB(2 M☉) was 55.9 instead of 20.2 L☉. The error was exact zero only at 1 M☉.
  - `rgb_radius` split the `gbp(22)`/`gbp(23)` coefficients one place off, and mixed clamped and unclamped Z, which gave negative radii for Z > 0.035.
  - GB(1) clamp corrected to SSE's `max(−4.8, …)`.
  - `sse` MS L, R, t_MS, L_BGB and R_GB now match the Fortran to machine precision.
- **SSE core mass** (`sse::evolve`): `mc_fraction_tms` (SSE `mctmsf`) is Mc_TMS/Mc_BGB, but was used as Mc/M. This gave the Sun a 75% core at the end of the MS and Mc/M up to 1.18 on the RGB for M > 2 M☉.
  - The core mass is now zero on the MS, follows η·Mc_BGB → Mc_BGB across the HG, and follows the SSE core mass–luminosity relation (`mcgbf`) on the RGB, capped at 1.
  - Above M_HeF this is an approximation; SSE uses `mcheif` there.
- **`sse::evolve` input handling**: mass ≤ 0, non-finite mass, NaN Z, and NaN or negative age previously returned a fabricated white dwarf or black hole. They now log a warning and return a zeroed MS state.
- **`evolution::evolutionary_phase`**: stars above ~35 M☉, where t_MS < 1 Myr, never reached `MainSequence`, because the fixed 1 Myr pre-MS cut ran past the end of their lives. The pre-MS cut is now min(1 Myr, 0.0005·t_MS), which leaves the Sun unchanged.
- **`soorat::temperature_to_bv`**: the Newton solver could step past the pole of the Ballesteros relation and diverge for hot stars (e.g. 20,000 K). It is replaced by the exact closed-form inverse, which is defined for every T > 0.
- **`spectral::planck_radiance`**: uses `exp_m1` so the Rayleigh–Jeans regime keeps full precision. Before, the relative error was 10⁻⁶ at hc/λkT ≈ 10⁻¹⁰.
- **Input validation**: `StarBuilder::build` now rejects NaN and infinite mass, radius, temperature, luminosity, age and metallicity. Before, NaN passed every `<= 0.0` check. Rate and spectral helpers return 0 for NaN inputs, as they already did for non-positive ones.

### Performance

Measured as an A/B within one binary that links the published `tara` 1.0.0 and this release, so both run under the same compiler (rustc 1.100.1) and criterion 0.8.2. The numbers are best-of-two. This machine's clock varies between runs, so only same-run pairs are compared. Full `bench-history.sh` output is in `bench-history.csv` and `BENCHMARKS.md`.

| Benchmark | 1.0.0 | 1.0.1 | Change |
|---|---:|---:|---|
| `soorat::temperature_to_bv` (10,000 K) | 86 ns | 9 ns | −90%: closed form replaces Newton iteration |
| `soorat::temperature_to_bv` (5,772 K) | 9 ns | 7 ns | −22% |
| `sse::ms_properties` | 867 ns | 954 ns | +10%: hook and β/γ terms now evaluated; was +30% before sharing ζ, μ and t_BGB across L, R and t_MS |
| `sse::evolve` (MS) | 934 ns | 972 ns | +4%: t_BGB and μ computed once instead of twice |
| `sse::evolve` (RGB) | 480 ns | 579 ns | +21%: core mass–luminosity relation now evaluated |
| `StarBuilder::build` | 18 ns | 18 ns | unchanged despite the finite checks; the error path is `#[cold]` |
| `luminosity::bolometric_correction` | 10 ns | 11 ns | within noise (Horner evaluation) |
| `spectral::planck_radiance_nm` (500 nm) | 8 ns | 9 ns | `exp_m1` only where exponent < 1 |

## [1.0.0] — 2026-03-31

The SSE, extended spectral class, soorat helper, bolometric correction and
example entries were listed under "Unreleased" at tag time but ship in the
1.0.0 tag; they are folded in here so the history matches the published crate.

### Added

- Core `Star` type with builder pattern, validation, and auto-classification from temperature
- `SpectralClass` enum (OBAFGKM) with Morgan-Keenan temperature boundaries
- `StarBuilder` with optional spectral class/subclass override, luminosity class, and metallicity
- `Star::sun()` convenience constructor with IAU 2015 nominal solar values
- Physical and astronomical constants module (IAU 2015, CODATA 2018)
- `TaraError` enum with `InvalidParameter`, `MathError`, `SpectralError`, `ModelError`, `Io` variants
- Hertzsprung-Russell diagram classification: spectral class from temperature, subclass interpolation, HR region identification, luminosity class from log(g), MK classification string formatting
- Stellar evolution: piecewise mass-luminosity relation (Duric 2004), main-sequence lifetime estimates, remnant type prediction, evolutionary phase determination including PostAgb transition, Chandrasekhar-limited white dwarf initial-final mass relation (Kalirai et al. 2008)
- Spectral analysis: Planck radiance (m and nm), non-relativistic and relativistic Doppler shift, thermal broadening, Gaussian/Lorentzian/pseudo-Voigt (Thompson et al. 1987) line profiles
- Nucleosynthesis: pp-chain, CNO cycle, and triple-alpha energy generation rates with calibrated power-law approximations (Hansen, Kawaler & Trimble 2004; Kippenhahn, Weigert & Weiss 2012), dominant process determination, pp-chain branch fraction model
- Stellar atmosphere: effective temperature (inverse Stefan-Boltzmann), log(g) surface gravity, grey atmosphere temperature profile (Eddington approximation), Kramers' opacity, electron scattering opacity, pressure scale height, linear and quadratic limb darkening
- Luminosity and magnitude: Stefan-Boltzmann luminosity, absolute bolometric magnitude, distance modulus, apparent/absolute magnitude conversion, bolometric correction from temperature
- Cross-crate bridges for falak (gravitational parameter, absolute magnitude from luminosity class), prakash (Wien peak wavelength, limb darkening from log(g)), and tanmatra (composition lifetime scaling, CNO fraction sigmoid)
- Soorat integration module (feature-gated `soorat-compat`): `HrDiagramPoint`, `EvolutionTrack`, `SpectralProfile`, `StarField`, `StarViz` visualization data structures
- Feature gates: `logging`, `optics`, `thermal`, `nuclear`, `soorat-compat`
- Logging module with `try_init()` (production, defaults to `warn`) and `try_init_dev()` (development, compact format with file/line, defaults to `debug`)
- Structured `tracing` instrumentation: `warn` on validation failures and non-physical inputs (star construction, evolution, atmosphere, spectral), `debug` on star construction, `trace` on Planck overflow guard
- Validation error messages include the actual offending value
- `#[non_exhaustive]` on all public enums and soorat structs
- `#[must_use]` on all pure functions
- `#![forbid(unsafe_code)]`
- Serde `Serialize` + `Deserialize` on all public types
- 89 unit tests with serde roundtrip coverage for every public type
- 7 cross-module integration tests (sun end-to-end, massive star, bridge round-trips, spectral pipeline, atmosphere chain, magnitude-distance consistency)
- Criterion benchmarks for star construction, bridge conversions, luminosity, atmosphere, evolution, spectral, and nucleosynthesis functions
- Soorat integration helpers: `HrDiagramPoint::from_star`, `EvolutionTrack::new`/`push_snapshot`/`from_sse_ms`, `SpectralProfile::from_star_blackbody`, `StarField::new`/`push`, `StarViz::from_star` — populate visualization structs from `Star` instances and SSE models
- `temperature_to_rgb` — Ballesteros (2012) blackbody color approximation for rendering
- `temperature_to_bv` — Ballesteros (2012) B-V color index via Newton inversion
- `StarField` `Default` impl, `len`/`is_empty` on `StarField` and `EvolutionTrack`
- `sse` module — analytic stellar evolution fitting formulae with full metallicity-dependent coefficients (Z ∈ [0.0001, 0.03]):
  - ZAMS anchors: `zams_luminosity`, `zams_radius`, `zams_temperature`, `zams_properties` (Tout et al. 1996, MNRAS 281, 257)
  - TMS anchors: `tms_luminosity`, `tms_radius`, `tms_temperature` (Hurley, Pols & Tout 2000, MNRAS 315, 543) with piecewise R_TMS formula (low-mass floor, high-mass rational, linear transition)
  - Lifetimes: `t_bgb` (base of giant branch time), `ms_lifetime_myr`, `ms_lifetime` (hook-corrected MS lifetime)
  - MS interpolation: `ms_luminosity`, `ms_radius`, `ms_temperature` with full HPT00 hook correction (α_L, β_L, η_L, δ_L for luminosity; α_R, β_R, γ_R, δ_R for radius)
  - `ms_properties` convenience function returning L, R, T at a given age
  - Post-MS: `lbgb` (luminosity at base of giant branch), `rgb_radius` (red giant branch radius), `rgb_luminosity` (RGB luminosity growth), `hg_luminosity`/`hg_radius` (Hertzsprung gap interpolation), `mc_fraction_tms` (core mass at TMS), `gb_params` (giant branch parameters)
  - `evolve(mass, z, age)` — unified evolution function returning `StellarState` (phase, L, R, T, core mass fraction) from ZAMS through remnant formation
  - `SsePhase` enum: MainSequence, HertzsprungGap, RedGiantBranch, CoreHeliumBurning, WhiteDwarf, NeutronStar, BlackHole
  - `StellarState` struct with serde support
  - `ZamsProperties` and `MsProperties` structs with serde support
- Extended spectral classes: `W` (Wolf-Rayet, >50,000 K), `L` (brown dwarf, 1,300–2,100 K), `T` (methane dwarf, 500–1,300 K), `Y` (ultra-cool, <500 K)
- Temperature boundary constants: `T_W_MIN`, `T_M_MIN`, `T_L_MIN`, `T_T_MIN`
- Three usage examples: `star_basics`, `spectral_analysis`, `nucleosynthesis`

### Changed

- Bolometric correction now uses Flower (1996) / Torres (2010) piecewise polynomial fit replacing the previous rough quadratic

### Fixed

- ZAMS radius coefficients A10, A15 corrected to match SSE source (sign errors in original transcription)
