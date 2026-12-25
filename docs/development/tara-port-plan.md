# tara Rust → Cyrius port plan

> **Plan of record.** The maintainer accepted D1–D19 (§0.2) on 2026-12-18 ("Accept all"), with one change to D5: the
> reserved `optics`, `thermal` and `nuclear` features are kept, not retired ("keep as they are probably roadmapped to
> incorporate the other libs when they came online that hadn't happend yet"). ADR 001 records the decisions.
> **M0 began on 2026-12-18** (the maintainer: "lets begin the porting of the project"). Progress is in
> [`state.md`](state.md).
>
> **Accuracy is the standard.** The maintainer, 2026-12-18: "Accuracy is the standard for the port, port transfer of
> rust is in functionalities and features if items need repair for oracle we will do it." Rust 1.1.0 decides *what*
> the port does; the oracle decides *what value* it gives. Where 1.1.0's result is not the accurate one, the port
> repairs it and ADR 002 records the repair; nothing is kept only because Rust did it. The first port brings over
> functionality and nothing else ("seems easier not messing with adding items for initial port just bringing over
> functionality"; D14).
>
> **Two references, each with its own job** (the family's rule, as bhava's plan states it; the maintainer, 2026-12-18:
> "we want to move away from Rust completely so no oracles in rust, other languages are acceptable to proof"):
> - **Functionality** comes from Rust **1.1.0** (tag `1.1.0`, on crates.io since 2026-12-12), kept in `rust-old/` and
>   read as text. It says which functions, types, constants, defaults, guards, check orders, log events and tests
>   exist. Nothing compiles, runs, links or edits it.
> - **Correct values** come from accuracy. Each golden value is the spec's formula, evaluated in the spec's operation
>   order with correctly rounded primitives (MPFR through Python). No golden value is "what Rust printed".
>
> **A third reference for SSE, for science, never for bits.** 1.1.0's SSE code is a line-by-line port of Jarrod
> Hurley's SSE Fortran. Hurley's Fortran stays the scientific reference: it is compared, measured and reported
> (class F), and it is never what a golden row is taken from (D3).
>
> **No Rust anywhere in the tooling, from day one.** Every generator, model, ledger and probe is Python (standard
> library plus MPFR through ctypes), with Fortran for the SSE cross-check (D3; gfortran 16.2.1 is installed: the
> maintainer, 2026-12-18, "Fortran is present").

| Thing | Value | Source |
|---|---|---|
| Rust source (spec) | tara **1.1.0** (tag `1.1.0`; crates.io 2026-12-12)<br>• **4,459** library code lines (no tests, comments or blanks) in 20 files; **3,319 of them (74 %) are SSE** (`sse.rs` 1,418, `sse/hrdiag.rs` 629, `sse/evolv.rs` 510, `sse/giant.rs` 342, `sse/tables.rs` 215, `sse/track.rs` 205)<br>• **108** public functions and methods; 14 public structs; 13 public enums, one carrying data (`TaraError`, 5 `String` variants); 31 public constants (147 `const` items in all, most of them SSE coefficient tables; no `static`)<br>• **26** serde types; 5 `#[serde(default…)]` fields (`StellarState`'s three 1.1.0 fields, `SseOptions`' two wind parameters); 2 `Option` fields (`StarBuilder`)<br>• no traits of its own; `Display` (1), `Default` (2), `From<io::Error>` (1); no generics beyond `impl Into<String>`; no `dyn`, no `HashMap`<br>• 5 features: `soorat-compat`, `logging`, and three reserved no-ops (`optics`, `thermal`, `nuclear`) | `Cargo.toml`, `src/`; counted 2026-12-18 by `grep` over the non-test part of each file |
| Rust health, 2026-12-18 (rustc 1.100.1) | **212 tests**: 200 unit, 11 integration, 1 doc (plus 1 `ignore`d doc block, `logging.rs:8`); all pass. 3 examples (`star_basics`, `spectral_analysis`, `nucleosynthesis`) | `cargo test --all-features`, run once for this table |
| Rust's math | **f64 throughout.** f32 appears only in the soorat visualization structs (6 `as f32` narrowings: `[f32; 3]` colors and positions, `StarViz.magnitude`, `.color_index`, `.radius`).<br>Library call sites: `powf` **230** (12 of them `10f64.powf`), `powi` **64**, `log10` 24, `ln` 17, `exp` 17, `sqrt` 17, `exp_m1` 1. No `sin`, `cos`, `atan2`, `tanh`, `cbrt`, `hypot`, `mul_add`, `floor` or `round`.<br>NaN-sensitive: `max` 99, `min` 63, `clamp` 44, `is_nan` 11, `is_finite` 5.<br>Float `as` casts: 12 | `grep` of non-test `src/` |
| Rust's text | 1 error-message site that prints an f64 with Rust's `{}` (`star.rs:212`: "… must be {requirement}, got {value}"); the MK string (`classification.rs:151`, e.g. `G2V`); `SpectralClass`'s `Display`; the 5 error Display prefixes. No Unicode processing, no time, no clock | `src/star.rs`, `src/classification.rs`, `src/error.rs` |
| Rust's state | `SseModel` (the ~80 metallicity coefficients, computed once); the winds integrator's per-call state (`evolv.rs`), including a `star()` memo keyed by `(kw, bits(M0), bits(M))`. No global state. Five `Vec` fields in the soorat structs, and `evolve_track`'s `Vec<StellarState>` result | `src/sse.rs`, `src/sse/evolv.rs:136`, `src/integration/soorat.rs` |
| Rust benchmark record | **57 criterion benches**, 2026-12-11T23:08:14Z (`BENCHMARKS.md`, `bench-history.csv`). The host varied up to ~1.7× between runs that day (1.1.0 CHANGELOG, Performance), so the column is indicative.<br>• `sse_evolve_tp_agb` 1.71 ms, `sse_model_evolve_track_40_ages` 1.56 ms, `sse_evolve_white_dwarf` 1.30 ms, `sse_evolve_core_he_burning` 1.28 ms (≈1.4 µs per integration step)<br>• `sse_evolve` (MS) 19.5 µs, `sse_model_evolve_ms` 10.6 µs, `sse_timescales` 4.2 µs, `sse_model_new` 2.6 µs<br>• closed-form functions 1–45 ns | `BENCHMARKS.md`, CHANGELOG 1.1.0 |
| 1.1.0's verification (lost) | 1.1.0 was checked against "an independent line-by-line Python transcription of Hurley's SSE", itself checked against "an interpreter that runs the original Fortran source text" (CHANGELOG 1.1.0, Verification). **Neither is in the repository or anywhere under `~/Repos`** (searched 2026-12-18). What survives is the 32 pinned reference rows in `sse.rs`'s tests (`evolve_matches_sse_reference` and `evolve_with_winds_matches_sse_reference`, 16 rows each, both compared at 1e-9) | `src/sse.rs:3009`, `:3179` |
| Cyrius toolchain | **6.7.21** (released 2026-12-15) is installed and current; 6.7.19 (2026-12-11) and 6.7.20 (2026-12-13) came between. Every sibling port pins **6.7.18** (D17) | `cyrius version`, `cyrius/CHANGELOG.md`, sibling `cyrius.cyml` |
| Cyrius libraries | **At 6.7.21 (D17), all from the stdlib, nothing vendored:**<br>• **ganita 1.5.0's opt-in correctly rounded tier**: `ganita_f64_exp_cr`, `_expm1_cr`, `_ln_cr`, `_log10_cr`, `_pow_cr` (`lib/ganita.cyr:14509–14651`; kimiya's `_km_cr_*` code, its signalling NaNs quieted; ganita ADR 0006). No port uses it yet (D10)<br>• **bayan 1.11.5**: JSON, and Rust's text for floats: `bayan_f64_to_display` (Rust's `{}`), `bayan_f64_to_json_serde` and their f32 forms (`lib/bayan.cyr:5897–5957`)<br>• **math**: Rust's `f64::min` / `max` (a NaN ignored on either side), `clamp`, `is_nan`, `is_finite`, `copysign`, `total_cmp` (`lib/math.cyr:875–1073`, CHANGELOG 6.7.21)<br>• sakshi + `log`; alloc, freelist, result, tagged, str, fmt, io; `[test]` assert, bench<br>**At 6.7.18 (the alternative):** the same leaves at their 6.7.18 versions, plus, vendored from the siblings, kimiya 2.0.2's correctly rounded set and NaN-semantic `min` / `max` (by `vendor_crmath.py`, as ushma, jivanu, mastishk, sharira, pramana and bhava do) and the shortest-digit printer (`fmtf.cyr`, by bhava's `vendor_fmtf.py`) | `~/.cyrius/versions/6.7.21/lib/`, sibling repos |
| AGNOS dependencies | **None.** tara 1.1.0 depends on serde, thiserror and tracing only. The `bridge` module converts primitive values for falak, prakash and tanmatra without importing them. The three reserved features add optional dependencies on prakash, ushma and kimiya only after the port is complete (D5) | `Cargo.toml`, `src/bridge.rs` |
| Dependents | • **kiran 1.0.0** (crates.io, Rust) is tara's only crates.io reverse dependency (checked 2026-12-18); no local repo.<br>• **prakash 2.15.2** (Cyrius) carries its own dependency-free tara bridge (`prakash/src/bridge.cyr:66`, stellar temperature → RGB); it imports nothing from tara.<br>• **falak 1.1.0** and **brahmanda 1.0.1** (Rust) name tara in their docs (falak's primitive-value bridges, ADR 003); neither depends on it.<br>• **soorat 2.0.1** (Cyrius) is what tara's `soorat-compat` structs are shaped for; it does not import tara.<br>• **joshua**: no local repo.<br>• The zugot recipe (`zugot/marketplace/tara.cyml`) still names **1.0.0** as a `rust-crate`. `agnosticos/docs/applications/libs/tara.md` lists tara as Rust, "Stable" | crates.io API, `~/Repos/*` |
| Target | tara **2.0.0** in Cyrius, f64 only (D1) | this document |

---

## 0. Decisions

### 0.1 Carried from the sibling ports (already the maintainer's rules)

- **tara ports to Cyrius like the other AGNOS libraries.** Rust 1.1.0 is the last Rust release; there is no Rust 1.2.
- **Rust is the functional spec, and accuracy is the reference.** `rust-old/` is read as text, never compiled, run,
  linked or edited, and the maintainer deletes it after 2.0. Golden values come from correctly rounded evaluation
  (MPFR), never from Rust output.
- **No Rust in the tooling.** Oracles, generators, ledgers and probes are Python: the standard library plus MPFR
  (`libmpfr.so.6`) through ctypes, so there are no Python packages and no Rust toolchain to pin. (kimiya began with a
  Rust oracle, `kimiya/docs/adr/0001-cyrius-port-with-rust-oracle.md`; every port after it, and tara, does not.)
- **Everything ports.** A Rust item leaves the 2.0 scope only for a reason written against the language review
  (§1.2): a capability the pin lacks, a measured cost, or nothing to test against.
- **The spec is frozen.** Where 1.1.0 is wrong, the port does it right and the divergence register (ADR 002) records
  it. Model changes from 1.1.0's roadmap do not fold in (D14).
- **Correctly rounded primitives.** Every transcendental is correctly rounded in binary64, so x86_64 ELF, x86_64 PE
  and aarch64 give the same bits.
- **The range-edge sweep happens inside each milestone**, not as a library-wide audit afterwards.
- **Upstream requests never block the port.** Each gap gets a local stand-in marked `UPSTREAM(Ln)`, a row in the
  ledger (§10) and a drafted issue in `docs/development/issues/`, unless upstream has already resolved it; then the
  row names the release that fixes it and nothing is filed. Before drafting, the target's open and archived issues
  and its CHANGELOG are checked for the same ask.
- **Use only what the pin vendors** (the maintainer to bhava, 2026-12-07: "only use what is currently pinned and
  insure any filings upstream are not already resolved").
- **Performance is measured, not gated.** Every criterion bench gets a Cyrius twin; the Rust column is 1.1.0's
  recorded run, because nothing re-runs Rust.
- **Three targets at every milestone**, run one at a time: x86_64 ELF, x86_64 PE (wine) and aarch64 (qemu).
- **The maintainer does all git.** Each verified milestone part ends with a summary and a request to commit.
  `VERSION` changes only with the maintainer's word (CLAUDE.md).

### 0.2 Accepted 2026-12-18 (the maintainer: "Accept all", with D5 changed)

| # | Question | Decision | Not chosen |
|---|---|---|---|
| D1 | **Version and precision.** 1.1.0 computes in f64 everywhere; f32 appears only in six soorat display fields. | **2.0.0, f64 only, one tier.** The siblings' rule (Rust 1.x → Cyrius 2.0.0). The six f32 fields stay f32 and are narrowed once, as 1.1.0's `as f32` does (round to nearest, ties to even). No `gen_f64.py`, no `src/f64/`, no `[lib.dual]`. | **Two tiers** (bhava, jantu, sharira): nothing in tara computes in f32, so an f32 tier would be a new library, not a port. |
| D2 | **The golden corpus in git** | **Generated, not committed.** `gen.py --write` fills `tests/golden/` before `cyrius test`; `scripts/oracle/digests.txt` (one sha256 a file) is committed and gated. | Commit the corpus: the SSE trajectory rows alone would be large and churn on every model fix. |
| D3 | **Independent models, and SSE's provenance** | **Two implementations plus a measured third for SSE.**<br>• **The Python model** (`scripts/oracle/model/`), transcribed from the Rust text *before* each Cyrius module, binary64 with every `+ − × ÷ √` IEEE-rounded (Python's float) and every transcendental through MPFR, in 1.1.0's operation order. It replaces 1.1.0's lost transcription.<br>• **The Cyrius port.**<br>• **Hurley's SSE Fortran, compiled by gfortran** (16.2.1, installed) at `-O0 -ffp-contract=off`. Measured against the model as class F: stellar type per row exact, M, M_c, L and R reported. It regenerates the 32 pinned rows and the 1.1.0 CHANGELOG's 1,056-row and 966-row grids without Rust.<br>• **The source** is Hurley's SSE package (Hurley, Pols & Tout 2000) **as AMUSE carries it**: `amusecode/amuse`, `src/amuse_sse/src/` (`sse.f`, `evolv1.f`, `hrdiag.f`, `star.f`, `mlwind.f`, `deltat.f`, `zcnsts.f`, `zfuncs.f`, `zdata.h`, `const_bse.h`, `mrenv.f`, `kick.f`, `ran3.f`, `evolve.in`, `README_SSE`). AMUSE imported it on 2009-07-10 and has never edited the Fortran since (its only later commits move the files, 2011 and 2025). AMUSE is Apache-2.0; the package's README asks only that Hurley, Pols & Tout (2000) be cited. Hurley's own download page at Swinburne returns 404 (checked 2026-12-18). M0 pins an AMUSE commit SHA and fetches and hashes the files; they are never committed.<br>• **COSMIC** (`COSMIC-PopSynth/COSMIC`, MIT, `src/cosmic/src/`) is a modified BSE tree. It is consulted, at a pinned commit, only for what 1.1.0 took from it above 100 M☉ (Hurley's stated range is 0.1–100 M☉): no mass cap, and R_TMS extrapolated above 200 M☉.<br>Guards against a misreading both the model and the port share: every Rust test, ported; the Fortran comparison; `mpfr_ref.py --check`; the invariants of §6.2. | (b) Rebuild 1.1.0's Python Fortran interpreter instead of using gfortran: more work, and an interpreter is itself unverified.<br>(c) No Fortran at all: the 32 pinned rows (ported as tests) are then the only link to SSE, and nothing checks the 1.1.0 grids again. |
| D4 | **Names.** Cyrius has one global namespace; the last duplicate definition wins. | `tara_*` functions, `Tara*` structs, `_tara_*` private helpers, `TARA_*` constants, enum members and error codes. Methods become `tara_<type>_<method>(p, …)`; SSE functions `tara_sse_*`; the soorat helpers `tara_soorat_*`. No identifier in any `*.cyr`, `*.tcyr`, `*.bcyr`, `*.fcyr` or `*.cyml` under `~/Repos` uses `tara_`, `_tara_`, `Tara[A-Z]` or `TARA_` (checked 2026-12-18). | `tr_`: 823 existing uses under `~/Repos`. |
| D5 | **Features → bundles.** Cargo features don't exist: `[features]` only selects optional `[deps.X]`; source is gated by `[lib.<profile>]` bundles or `-D` / `#ifdef`. | • **`[lib]`, one core bundle**, `dist/tara.cyr`, with every module **including the soorat structs**: `soorat-compat` adds no dependency, and DCE drops what a consumer never calls.<br>• **`logging`** becomes `-D TARA_LOGGING` with `#ifdef`: zero cost when off, as in Rust (D9).<br>• **`optics`, `thermal`, `nuclear` are kept** as the bridges 1.0.0 reserved them for: to **prakash** (optics), **ushma** (thermal) and **kimiya** (nuclear). 1.0.0 declared those three as optional dependencies but never called them; 1.0.1 removed the dependencies and kept the names. All three are now Cyrius libraries (prakash 2.15.2, ushma 2.0.1, kimiya 2.0.2, each pinned at cyrius 6.7.18).<br>• **The port does not need them, and does not touch them** (the maintainer, 2026-12-18: "they should be done after port is complete"). 2.0.0 carries them as 1.1.0 has them: reserved, with no code, and no milestone M0–M8 reads, builds or tests prakash, ushma or kimiya. In Cyrius a `[features]` entry only selects an optional dependency, so each name enters `cyrius.cyml` with its bridge, **after the port is complete** (2.0.0 and its 2.0.x audit; §12): an optional `[deps.<sibling>]` at a pinned tag, `[features] optics = ["prakash"]` (named for tara's feature, never the dependency's name), and a bridge-only bundle `[lib.optics]` → `dist/tara-optics.cyr`, as bhava's bridges are built. Until then the README, the roadmap and ADR 002 reserve the three names.<br>• This settles the 1.0.1 audit's open roadmap question: real bridges, not retirement. What each bridge carries is decided in its own ADR (§12). | A `[lib.soorat]` bundle (bhava's bridge-only bundles): there is no dependency to isolate.<br>Retiring the three names (the first draft's proposal; the maintainer kept them). |
| D6 | **JSON** | **Hand-written codecs on bayan, byte-compatible with 1.x serde_json both ways**, for every value its reader keeps:<br>• field names and order as declared; unit enums as their variant names (`"G"`, `"MainSequence"`); `TaraError` externally tagged (`{"InvalidParameter":"…"}`); `Option` as `null`<br>• `#[serde(default)]`: a 1.0.x `StellarState` without `stellar_type`, `mass_solar`, `core_mass_solar` reads with their defaults; `SseOptions` without `reimers_eta` / `helium_wind` reads 0.5<br>• floats as serde_json 1.0.157 writes them (its formatter is zmij 1.0.23, per `Cargo.lock`, which is on the maintainer's host and not in git): shortest round-trip binary64 text, and shortest binary32 text for the f32 fields; a non-finite float writes `null`, which no reader takes. The versions are recorded in ADR 004, so they outlive `rust-old/` (as bhava's ADR 011 does)<br>• `StarBuilder`'s private fields too, as its derive writes them | `#derive` JSON (the siblings' reasons: no `default`, `Option` or tagged forms; f32 written widened). |
| D7 | **Errors** | `TARA_ERR_*` codes, append-only: 1.1.0's `TaraError` variants in order (`INVALID_PARAMETER`, `MATH`, `SPECTRAL`, `MODEL`, `IO`), then the port's own (`OUT_OF_MEMORY`, `DESERIALIZE`, `BUFFER_TOO_SMALL`). A `TaraError` record holds the code and the message text. **Display text matches 1.1.0 byte for byte**, including the offending value printed as Rust's `{}` prints an f64 (shortest round-trip digits, positional, never an exponent: `1e-7` prints `0.0000001`; `NaN`, `inf`, `-inf`). `From<std::io::Error>` is not carried (tara does no I/O); the `IO` code stays so 1.x error documents still read. | Codes with no text (sharira D7): loses the messages, and `star.rs`'s validation text is the only place a caller learns which field failed. |
| D8 | **Collections and strings** | `Vec` fields become owned record arrays with fallible growth and `_drop` (`EvolutionTrack.points` / `.ages`, `SpectralProfile`'s three, `StarField.stars`, and `evolve_track`'s result); `String` fields (`HrDiagramPoint.spectral_class`, `EvolutionTrack.label`) become owned byte strings; `&[f64]` becomes pointer + count. Growth failure returns `TARA_ERR_OUT_OF_MEMORY` where Rust would abort. | `vec.cyr` with abort-on-OOM: breaks "no abort path". |
| D9 | **Logging** | sakshi + `lib/log.cyr`, level-gated, under `#ifdef TARA_LOGGING` (D5). 1.1.0's 16 events keep their levels and texts (warn on rejected input, debug on star construction, trace on the Planck overflow guard). `try_init` / `try_init_dev` become `tara_log_init()` / `tara_log_init_dev()`, defaulting to `warn` / `debug` as 1.1.0 does, and reading **`TARA_LOG`** where 1.1.0 read `RUST_LOG` (an ADR 002 row). *As built (M1 part 2): sakshi alone. Its levels are Rust's numbers, so `lib/log.cyr` had nothing left to do.* | Keep `RUST_LOG`: a Rust name in a library leaving Rust. |
| D10 | **Correctly rounded math, and Rust's float semantics** | **At 6.7.21: ganita's correctly rounded tier from the stdlib** (`ganita_f64_{exp,expm1,ln,log10,pow}_cr`), called through thin `_tara_exp` … `_tara_pow` wrappers so a later swap is one file. tara is its first port consumer, so P2 verifies it over tara's argument ranges on the three targets before M1. `sqrt` is the hardware's, already correctly rounded. (At 6.7.18: vendor kimiya 2.0.2's set, as the siblings do.)<br>• **`powi` is correctly rounded**: `x.powi(n)` is x^n, so `_tara_powi(x, n)` is ganita's `pow_cr(x, n)` (class C), as sangha's ADR 006 made it ("`powi(δ, n)` becomes the correctly rounded `pow(δ, n)`"). 1.1.0's value is the square-and-multiply loop of compiler-builtins' `__powidf2`, two or more roundings for n ≥ 3, so it can be an ulp or more off; that is a repair for the oracle, recorded in ADR 002 with the rows class F (1) lists. For n = 2 nothing changes: `x·x` is one rounding, already the correctly rounded square, so `_tara_powi` may compute it so. tara's 64 calls use n = 3 (19), 5 (14), 4 (12), 2 (6), 6 (5), 11 (2), and 7, 8, 10, 19, 40, −3 once each. *Changed 2026-12-18 under the maintainer's accuracy standard; the first accepted text transcribed `__powidf2`.*<br>• `f64::max` / `min` ignore a NaN on either side; `clamp` returns NaN for a NaN input: 6.7.21's `f64_min` / `f64_max` / `f64_clamp` do the same; ±0 and both-NaN cases are pinned by rows.<br>• `10f64.powf(x)` stays `pow(10, x)`, never `exp10`: the same correctly rounded value, and the spec's operation. | **Transcribe `__powidf2`** (kimiya's `_km_powi`, `kimiya/src/mathx.cyr:112–136`; jivanu, pramana, tanmatra): 1.1.0's bits, but they are a rounding error rather than the accurate value (sangha ADR 006's words), so the accuracy standard rules it out.<br>The stdlib's builtin `exp` / `ln`: within 1 ulp but not correctly rounded, and not identical across x86_64 and aarch64 (cyrius guide, Math). |
| D11 | **SSE's shape** | Keep 1.1.0's structure and **Fortran 1-based numbering** (`sse/giant`, `track`, `hrdiag`, `evolv` index their arrays from 1, as `zcnsts.f` / `star.f` / `hrdiag.f` do) so a line of the port can be read against both `rust-old/` and the Fortran. The coefficient tables (`tables.rs`'s `xg` / `xh` and `sse.rs`'s `const` arrays, ~200 lines of numbers) are **generated** by `gen.py` from the spec record into `src/sse_data.cyr` (class A), never typed by hand. `SseModel` becomes `TaraSseModel` built by `tara_sse_model_new(out, z)`. | Renumber from 0: every line then needs an offset to check against either source. |
| D12 | **Freeze the spec's facts at M0** | `scripts/oracle/spec_facts.py` records every constant, table, default, signature and test name the tooling reads from `rust-old/`, so `rust-old/` can be deleted after 2.0 without breaking a script (bhava D17, jivanu ADR 008, mastishk's `spec_values.py`). | Discover it at deletion time. |
| D13 | **Debug, PartialEq, Clone** | `_eq` for every 1.1.0 `PartialEq` derive (25); `Copy` / `Clone` become struct copies, or `_clone` for the owners of D8; **`Debug` is not carried**: JSON is the text form (bhava D13, bodh, sangha, jivanu). | Carry `{:?}` writers no consumer reads. |
| D14 | **1.1.0's "Carried to the Cyrius port" backlog** | **None of it folds into 2.0.0.** Gamow-form pp / CNO rates, SSE `mrenv` and spin, the faster wind integration, Bloecker / Vink / Nugis & Lamers / de Jager winds, Fryer remnants, pair instability, Cummings IFMR, BSE, common envelope, kicks, IMF sampling, compact-object structure, synthetic photometry and yields: each lands in 2.1+ with its own ADR and golden rows, so parity with 1.1.0 can prove the port. The three reserved bridges (D5) also wait until the port is complete. | Fold model changes in: parity could no longer prove the port. |
| D15 | **Milestone order** | **Dependency order**, because no Cyrius consumer is waiting (prakash's tara bridge is self-contained; kiran and joshua have no local repo): foundation → the closed-form modules → SSE in four steps (main sequence; giant branch and timescales; `hrdiag` and constant-mass evolution; the winds integrator) → soorat → release (§7). | Module order as in `lib.rs`; or SSE first, as the largest risk: it needs the foundation regardless. |
| D16 | **Rust users meanwhile** | crates.io keeps `tara = "1"` (1.1.0, the final Rust release) for kiran. The zugot recipe moves from 1.0.0 to 1.1.0 now, and to the Cyrius bundle at 2.0.0; a crates.io deprecation notice follows 2.0.0. | — |
| D17 | **The toolchain pin** | **6.7.21**, the current release. Nothing forces 6.7.18: tara has no AGNOS dependency, and no Cyrius consumer bundles it with the 6.7.18 siblings. What 6.7.19–6.7.21 bring removes most of what the siblings had to vendor or work around (§1.2, §10): ganita's correctly rounded tier (D10), bayan's Rust `{}` and serde float printers (D6, D7), Rust's f64 helpers (D10), a `cyrius port` that no longer overwrites project docs (fixed in 6.7.20), the exponent-literal error that names the problem (6.7.20; D19), and DCE that drops dead tables and literals (6.7.21). The cost: tara's bundle needs a consumer on 6.7.21 or later, and tara is the first port on this pin and the first user of ganita's tier (P2). | **6.7.18, with the family**: kimiya's set, bayan, sakshi and the printers were all verified there by the siblings; tara would then vendor kimiya 2.0.2 and `fmtf.cyr`, hand-write the NaN helpers, and repair `cyrius port`'s overwrites (I/2026-11-08, archived as fixed in 6.7.20). |
| D18 | **When to start** | **No start gate**: tara has no AGNOS dependency to wait for. The decisions are accepted (2026-12-18); M0 begins when the maintainer says to start. | — |
| D19 | **Fixed arrays, float literals and wide returns** | • **Arrays in structs**: Cyrius has no fixed-array field type (cyrius guide, "Field types"). The public `[f32; 3]` fields (`HrDiagramPoint.color`, `StarViz.position`), `temperature_to_rgb`'s `[f32; 3]` result and `EvolutionTrack.points`' `[f64; 3]` elements become inline records (`TaraF32x3`, `TaraF64x3`), written to JSON as 1.x's three-number arrays. The private SSE blocks (`a[78]`, `zp[15]`, `tscls[15]`, `lums[9]`, `gb[10]`, `ts: &[f64; 15]`) become f64 blocks in the owning record's allocation, indexed 1-based (D11); P1 chooses between a `*f64` field and generated accessors by cost, since `#inline` refuses helpers with a pointer parameter (I/2026-11-11-inline-refuses-small-numeric-helpers). *Settled by P1, 2026-12-18: neither. Each cell is a **named field** (`t.tscls_1`, `c.a_38`), the fastest of four layouts timed, because every index in 1.1.0's SSE code is a constant (`port-parity.md`, P1).*<br>• **Float literals**: Cyrius has no exponent form; a positional literal is the correctly rounded binary64 of its digits (cyrius guide, Literals), the same rule as Rust's. tara's ~539 exponent-form literals are written positionally, and `scripts/literals.py --check` (gated) proves every float literal in `src/` has the same binary64 as its spec counterpart, from the spec record (D12). Tables are generated outright (D11).<br>• **Returns**: a call returns at most 3 values. `rgamma_coeffs`' 7 (`sse/giant.rs`) and any f32 result (`fn f(): f32` is refused, I/2026-11-15-f32-returns-consts-and-f16, open) go through an out-record. | Hex bit patterns for every literal: exact, but unreadable against the spec; kept only for NaN / ±inf constants, which no literal spells. |

---

## 1. References and the language

### 1.1 Porting models (method only)

- **jivanu** (3,174 lines; plan to 2.0.0 in two days, about 26 parts) is the **structural template**: an f64-only,
  single-tier science library with Python and MPFR from M0 (its plan's P3), Euler and RK4 trajectories as class T,
  iterative code "transcribed exactly — same operation order, tolerances, iteration caps … and termination tests"
  (P10), a vendored `expm1`, and `spec_facts.txt` for life after `rust-old/` (its ADR 008).
- **mastishk** (4,628 lines, f64 everywhere, about 39 parts) for the most complete `scripts/gates.sh` (MPFR and
  `gen.py --check`, `cr_verify --quick` and `cyrius test` on the three targets with their parity summaries compared,
  the example on three targets, fuzz, coverage, `deps --locked`, the upstream ledger, the probes) and for
  `scripts/oracle/spec_values.py`, the record that let it delete its Rust text.
- **bhava** for the newest oracle layout (`gen.py`, `mpfr_ref.py`, `cr_verify.py`, `spec_facts.py`, `rustsrc.py`,
  `golden.py` and `libm_model.py` under `scripts/oracle/`), the benchmark method of
  `docs/benchmarks-rust-v-cyrius.md`, and the shape of this document. tara drops what only two tiers, text, time and
  storage needed (`gen_f64.py`, `ucd.cyr`, `time.cyr`, patra).
- **kimiya** (f64 science, correctly rounded since its ADR 0006) for the math ganita's tier is built from, `_km_powi`,
  `cr_verify.py`, and how an f64 numeric library reports its benchmarks.
- **pramana** (4,454 lines, about 60 parts) for putting a library's soorat structs into its core bundle with JSON
  (its D9), and for a corpus whose sha256 digests are committed while the rows are not (its ADR 010).
- **sangha** for Display text byte for byte, and for `powi` as the correctly rounded `pow` (its ADR 006; D10).
- **vidya** (`content/cyrius/field_notes/language/*.cyml`) for the gotchas met in real Cyrius work, read before each
  milestone's first module, and `content/cyrius/ecosystem.cyml` to list tara among the ports once M0 begins.

Every port in the family ships 2.0.0 from a final Rust 1.x; every one after kimiya, tanmatra and ushma kept Rust out
of its oracle (pramana removed its cargo oracle mid-port, ADR 010; soorat's ADR 0003: "Correctness is the oracle").
Each later port freezes the spec (a defect is fixed in the port, with a divergence row) rather than patching Rust,
which kimiya and pramana did first.

### 1.2 Language review: Cyrius 6.7.21 (and 6.7.18) against tara's Rust surface

G is `cyrius/docs/guides/cyrius-guide.md`; I/ is `cyrius/docs/development/issues/`. Each row was read on
2026-12-18; P1 re-runs the ones marked † on the three targets at M0.

| # | tara needs | Cyrius | Gap | Handling |
|---|---|---|---|---|
| 1 | f64 parameters, returns, struct fields, globals | `x: f64`, `fn f(): f64`, typed fields; `const` without annotation, arithmetic on constants exact (G, Types) | no | — |
| 2 | ~539 exponent-form literals (`6.674_30e-11`, `1.988_409_87e30`; 211 in `sse/tables.rs`) | positional decimal literals are the correctly rounded binary64 of their digits, any length (since 6.6.10); **no exponent form**: from 6.7.20 `1e-14` is an error that says so (G:52–60) | yes | D19: written positionally, held to the spec's bits by `literals.py --check`; tables generated (D11) |
| 3 | operator typing, NaN, ±0 | an operator is typed by its **left** operand (`2 * x` multiplies bits; write `2.0 * x`); an integer constant stored into an f64 slot keeps its bits and warns; `if (x)` tests bits, so `-0.0` is true (a warning from 6.7.20). 6.7.21 adds `f64_is_nan`, `copysign`, `total_cmp` and typed `F64_*` (G, Types; `lib/math.cyr:1050–1073`) | partly | every float warning is an error in the gates; `0.0 - x` / `-x`; 6.7.21's helpers |
| 4 | `max` 99 / `min` 63 / `clamp` 44, Rust's NaN rules | 6.7.21's `f64_min` / `f64_max` ignore a NaN on either side, as Rust's; `f64_clamp` passes a NaN through (`lib/math.cyr:875–903`). At 6.7.18 the compare alone dropped a NaN only as `a` | no at 6.7.21 | D10; ±0 and two-NaN rows pinned |
| 5 | `pow` 230, `log10` 24, `ln` / `exp` 17, `expm1` 1, correctly rounded | builtins `exp`, `ln`, `sin`, `cos` are within 1 ulp but **not correctly rounded and differ between x86_64 and aarch64**; no builtin `log10`, `expm1` or `pow` (G, Math). ganita 1.5.0 (6.7.19+) has an opt-in correctly rounded tier | no at 6.7.19+ | D10: ganita's `_cr` tier; P2 † |
| 6 | `powi` 64 | none in the stdlib | — | `_tara_powi`: ganita's `pow_cr(x, n)` (D10) |
| 7 | 2- and 3-value returns (`pp_branch_fractions`, `hrdiag`, `deltat`, `perturb`); one private 7-value return (`rgamma_coeffs`) | `fn f(): (f64, f64, f64)` and `var a, b, c = f();`; **at most 3 values** (G, Multi-Return) | partly | D19: an out-record for the 7 |
| 8 | fixed arrays: public `[f32; 3]`, `Vec<[f64; 3]>`; private `[f64; 78]`, `[f64; 15]` ×2, `[f64; 10]`, `[f64; 9]` struct fields; `&[f64; N]` params | field types are scalars, structs (inline, declared above), tuples (inline 8-byte slots, 6.7.7), pointers, `Vec` handles: **no fixed-array field** (G, Field types). Top-level `var t: f64[N] = {…}` tables live in the image; a fn-local array takes no initializer | yes | D19 † |
| 9 | 13 unit enums, `#[non_exhaustive]`; `from_kw` | integer members with explicit values; names are global, so prefixed (G, Enums); conversion from an integer is a hand range check | no | `TARA_*`, append-only, `_ =>` arm |
| 10 | `Result<T, TaraError>`, 5 `String` variants | value-form `Result` / `Option` (`lib/result.cyr`, `lib/tagged.cyr`): a tag and **one word**; `?` propagates; the payload comes back untyped (rebind `: f64`); 6.7.21 refuses a struct value as a payload (G, `?` Propagation) | partly | D7: code + `TaraError` record |
| 11 | `Vec<StellarState>` and four other `Vec` fields; two `String` fields | `vec` of words, `alloc` / `freelist`, `str_builder` | partly | D8: owned record arrays with fallible growth |
| 12 | serde on 26 types; serde_json's text | `#derive` JSON has no array form, no tagged variants, prefixed variant names and Grisu2 digits (I/2026-11-11-derive-json-no-vector…). bayan 1.11.5 parses, and its `bayan_f64_to_json_serde` / `bayan_f32_to_json_serde` write serde_json's shortest text (`lib/bayan.cyr:5897`, `:5938`); at 6.7.18 there is no shortest printer and siblings vendor `fmtf.cyr` | no at 6.7.19+ | D6: hand codecs on bayan's tree and printers |
| 13 | Rust's `{}` for an f64 in the error text | `bayan_f64_to_display`: "as Rust's `{}` writes an f64 … always positional, no ".0", and "NaN", "inf", "-inf"" (`lib/bayan.cyr:5912–5915`) | no at 6.7.19+ | D7; P7 † |
| 14 | `tracing` events (16), `logging` feature | sakshi + `log.cyr`; `#ifdef` / `-D`; `[features]` selects only optional dependencies; `-D N=V` is silently wrong (I/2026-12-07-cli-define…) | no | D9: `-D TARA_LOGGING`, a bare name |
| 15 | criterion (57), `#[test]` (212), coverage, docs | `.bcyr` (`lib/bench.cyr` prints `name: X avg (min= max=) [N iters]`), `.tcyr` with `assert_eq` on raw words (bit-exact), `.fcyr` fuzz, `coverage --exec`, `cyrius doc --check`, `audit`, `distlib`; `--win`, `--aarch64` | no | an ulp helper in `tests/` for class F reports only |
| 16 | closures (`evolv.rs`'s `dt_l`) | closures exist; an f64 captured by a closure was untyped until 6.7.19 | no | private functions instead, as the siblings do |
| 17 | `cyrius port` | moves the Rust tree to `rust-old/` and scaffolds; at 6.7.18 it overwrote CLAUDE.md, the roadmap and CI files, wrote 0.1.0 and left `bench` out (I/2026-11-08-cyrius-port-clobbers-project-docs-and-omits-bench, archived: fixed in 6.7.20) | no at 6.7.20+ | §5 step 1 still checks `--dry-run` first |
| 18 | hot loops over records | `#inline` refuses helpers with more than two parameters or a pointer parameter (I/2026-11-11-inline-refuses-small-numeric-helpers); struct values cost about 2.5× f64 locals in pair loops (I/2026-11-11-struct-values-and-f64v4-lanes-cost-in-pair-loops) | perf only | measured (§9); D19's array layout chosen by P1's cost |
| 19 | static tables (~3 KB of SSE coefficients) | the static-data advisory fires above 131,072 B; DCE drops dead tables and literals from 6.7.21 | no | — |

**The top gotchas for this port**, in the order they will bite: the left operand types the operator; an untyped
value (a `Result` payload, `load64`, `var z = 0.0` without `: f64`) computes on bits; no exponent literals; no array
fields; three return values at most; builtin transcendentals are neither correctly rounded nor the same across
targets.

---

## 2. What is different about tara

- **Numerics, not text.** 74 % of the library is SSE: fitting formulae, ~80 metallicity coefficients, and a
  time-stepped integrator. The text surface is one error message, one MK string and five Display prefixes; there is
  no time, clock, Unicode or storage. Most of bhava's machinery (text, time, storage, two tiers) is not needed.
- **`pow` everywhere.** 230 `powf` sites against 17 `exp` and 17 `ln`. A correctly rounded `pow` costs about
  133–138 ns per call in kimiya's record (`kimiya/docs/benchmarks-rust-v-cyrius.md:71`, `:155`), and SSE calls it many
  times per integration step. This is the port's main performance risk (§9, P5).
- **A time-stepped integrator.** `evolve` with winds is a literal port of `evolv1`'s step control, including its
  trial `hrdiag` calls (CHANGELOG 1.1.0). Every step's state feeds the next, so parity is a **trajectory** (class T):
  every frame bit for bit between the model and the port. Against 1.1.0's own bits it is measured (class F), because
  one correctly rounded `pow` that differs from glibc's by an ulp can move a step boundary.
- **Fortran pedigree.** `zcnsts.f`, `zfuncs.f`, `star.f`, `hrdiag.f`, `mlwind.f`, `deltat.f` and `evolv1.f`, with
  1-based arrays kept (D11). The Fortran is a third reference only for SSE (D3).
- **The verification model is gone.** 1.1.0's Python transcription and Fortran interpreter were never committed.
  M0 rebuilds the model (D3), and that is the single largest piece of M0.
- **No dependencies, few dependents.** Nothing gates the start (D18), and the only Rust dependent (kiran 1.0.0) stays
  on crates.io 1.x (D16).
- **Small.** 4,459 lines against bhava's 11,237, sharira's 2,617 and mastishk's 4,628 (bhava's plan §2); 212 tests;
  57 benches; 26 serde types.

---

## 3. Accuracy

- **Method** (as in the siblings):
  - `gen.py` evaluates the Python model, transcribed from the Rust text;
  - every `+ − × ÷ √` is rounded to binary64 (Python's float is IEEE binary64, and `math.sqrt` is correctly rounded;
    the model never uses Python's `**` or `math.pow` on floats, which call the C library);
  - every transcendental (`exp`, `expm1`, `ln`, `log10`, `pow`) is evaluated in MPFR and rounded once;
  - `powi(x, n)` is x^n in MPFR, rounded once, like any other transcendental (D10);
  - 1.1.0's operation order is kept, with no regrouping.
- **Where Cyrius beats 1.1.0.** On x86_64 Linux, 1.1.0 calls glibc's `pow`, `exp`, `log`, `log10` and `expm1`,
  which misround a small fraction of arguments (kimiya measured glibc's `log10` misrounding 4.6 % of its golden
  arguments, `kimiya/docs/adr/0006-correct-rounding-is-the-accuracy-target.md:27`). The port is correctly rounded on
  all three targets. Class F (1) lists every closed-form row where 1.1.0's bits, modelled with glibc through ctypes
  (`libm_model.py`, bhava's method), differ.
- **Where it moves SSE.** In the integrator a one-ulp change can shift a step boundary and, near the end of the
  TP-AGB, grow: 1.1.0 already saw 48 of 1,056 rows agree with SSE only to ≤ 8×10⁻¹⁰ because "integer-power rounding
  amplified near the end of the TP-AGB" (CHANGELOG 1.1.0). **Probe P4 measures it before any Cyrius code**: the
  model run twice over the 1,056-row grid, once with MPFR's `pow` and once with glibc's through ctypes. P4 tells
  whether the 16 pinned winds rows still meet their 1e-9 tolerance under correct rounding.
- **The 32 pinned SSE rows are repaired to the oracle.** 1.1.0's tests (`evolve_matches_sse_reference`,
  `evolve_with_winds_matches_sse_reference`) are functionality: they say which masses, metallicities and ages are
  checked and which stellar type each must reach, and they are ported as such. Their expected M, M_c, L and R came
  from SSE run on glibc's rounding, so in the port they come from the oracle (the model), gated at 0 ulp like every
  other row. Their 1.1.0 values become a measurement (class F (3)): P4 reports how far correct rounding moved each,
  and ADR 002 records any row that moved past its 1.1.0 tolerance. A tolerance is never widened to keep an old value.
- **Where accuracy costs.** P5 counts, in the model, the transcendental calls per integration step and per closed-form
  function, and times ganita's `_cr` primitives on this host's x86_64 ELF. That predicts each SSE twin before it is
  written (§9).

---

## 4. Scope

### 4.1 Everything, by milestone

| Milestone | Rust modules | Code lines | Unit tests | Benches | Cyrius module(s) |
|---|---|---|---|---|---|
| M1 | `constants`, `error`, `logging`, `lib`, `integration/mod` *(plus the math wrappers, JSON and owned arrays)* | 88 | 6 | — | `mathx.cyr` (ganita's `_cr` wrappers, `powi`, Rust's NaN rules), `constants.cyr` (generated), `error.cyr`, `logging.cyr`, `json.cyr`, `owned.cyr` |
| M2 | `star`, `classification`, `luminosity`, `atmosphere`, `spectral`, `nucleosynthesis`, `evolution`, `bridge` | 840 | 98 | 28 | one `.cyr` each |
| M3 | `sse.rs` (ZAMS / TMS anchors, `t_bgb`, MS lifetime, MS L and R with the hook, `ms_properties`, `lbgb`, `rgb_radius`), `sse/tables.rs` | part of 1,418; 215 | 39 | 10 | `sse_data.cyr` (generated), `sse_ms.cyr` |
| M4 | `sse/giant.rs` (zcnsts GB part, zfuncs), `sse/track.rs` (star.f), `mc_fraction_tms`, `hg_*` / `rgb_luminosity` | 342; 205 | 3 | 3 | `sse_giant.cyr`, `sse_track.cyr` |
| M5 | `sse/hrdiag.rs`; `timescales`; `evolve_with` and `evolve_helium_star_with` at η = 0 (the analytic path); the types and options | 629 | 12 | 3 | `sse_types.cyr`, `sse_hrdiag.cyr`, `sse.cyr` (public API) |
| M6 | `sse/evolv.rs` (evolv1, mlwind, deltat): `evolve` and `evolve_helium_star` (winds by default), `evolve_with` with winds, `SseModel`, `evolve_track` | 510 | 22 | 9 | `sse_evolv.cyr`, `sse_model.cyr` |
| M7 | `integration/soorat.rs` | 212 | 20 | 4 | `soorat.cyr` |
| M8 | `tests/integration.rs`, the doc test (`sse.rs:21`), the 3 examples | — | 11 integration, 1 doc | — | `docs/examples/*.cyr` + `.expected` |

**Totals:** 4,459 lines; 108 of 108 public functions and methods ported or mapped to an ADR 002 row; 200 unit,
11 integration and 1 doc test; 57 of 57 benches. The split of `sse.rs`'s 76 tests across M3–M6 was
settled by the ledger at M0 (`rust_test_ledger.py`), by which function each test calls, and two functions moved with it:
`mc_fraction_tms` calls `giant.rs` (M4), and `timescales` calls `hrdiag.rs`'s `remnant_formation_time` (M5). Each module's JSON codecs,
`_eq` and range-edge rows land in that module's part.

### 4.2 Rust features → Cyrius

| Rust feature | Cyrius |
|---|---|
| *(default)* | `[lib]`, `dist/tara.cyr` |
| `soorat-compat` | `[lib]`; DCE drops it when unused (D5) |
| `logging` | `-D TARA_LOGGING`; `TARA_LOG` (D9) |
| `optics`, `thermal`, `nuclear` | reserved in 2.0.0, with no code, as in 1.1.0; each becomes an optional dependency on prakash / ushma / kimiya with a bridge-only bundle after the port is complete (D5, §12) |

### 4.3 API changes in the Cyrius version (seed for ADR 002)

| # | Rust 1.1.0 | Cyrius 2.0.0 | Golden comparison |
|---|---|---|---|
| 1 | methods, `new`, `Default`, builders | `tara_<type>_<method>(p, …)`, `tara_<type>_new(out, …)`, `tara_<type>_default(out)`; `StarBuilder`'s chained setters become setters on a builder record | per function |
| 2 | `Result<T, TaraError>`, `TaraError` | value-form `Result` or `TARA_ERR_*` code plus out-pointer; Display text byte for byte (D7) | code and text, class A |
| 3 | `From<std::io::Error> for TaraError` | not carried; the `IO` code stays (D7) | — |
| 4 | `Option<T>` returns (`timescales`, `StellarType::from_kw`) and `StarBuilder`'s `Option` fields | presence flag plus out-pointer; −1 for "no subclass" | class A |
| 5 | `Vec` / `String` fields, `impl Into<String>` | owned record arrays and byte strings with fallible growth; `_drop`, `_clone` (D8) | element-wise; text as bytes, class A |
| 6 | `#[non_exhaustive]` enums | integer `TARA_*` members, append-only, with the `_ =>` arm | class A |
| 7 | multi-value returns, e.g. `pp_branch_fractions` → `(f64, f64, f64)` | Cyrius multi-return `return (a, b, c)` | per value |
| 8 | `logging::try_init` reading `RUST_LOG` | `tara_log_init` reading `TARA_LOG` (D9) | parsing rows, class A |
| 9 | the reserved features `optics`, `thermal`, `nuclear` (empty Cargo features) | reserved names, not yet in `cyrius.cyml`: a Cyrius feature must select a dependency, so each enters with its bridge after the port is complete (D5) | — |
| 10 | glibc's `pow` / `exp` / `log` / `log10` / `expm1` | correctly rounded (D10) | class F (1), listed |
| 11 | `powi`: compiler-builtins' square-and-multiply, more than one rounding for n ≥ 3 | correctly rounded x^n (D10) | class F (1), listed |
| 12 | the 32 pinned SSE test rows' expected values (SSE on glibc's rounding) | the oracle's values; 1.1.0's measured (§3) | class F (3) |

### 4.4 Not carried

Rust mechanics only: `#[inline]` (`#must_use` stays), lifetimes, `Clone` / `Copy` derives (struct copies or `_clone`),
`Hash` and `Eq` derives, `Debug` (D13), `#![forbid(unsafe_code)]`, `#![warn(missing_docs)]` (`cyrius doc --check`
takes its place). Dependencies: serde, serde_json, thiserror, tracing, tracing-subscriber, criterion.

Nothing observable is dropped except `From<std::io::Error>` (D7), `RUST_LOG`'s name (D9) and `Debug` text (D13). The
three reserved features stay reserved (D5).

---

## 5. M0: prep, then initialize with `cyrius port`

0. **Freeze the spec.** *Maintainer: git only.*
   - 1.1.0 is tagged and on crates.io (2026-12-12). Date its CHANGELOG entry, which still reads "Unreleased".
   - Move the zugot recipe from 1.0.0 to 1.1.0 (D16).
   - The 2026-12-11T23:08:14Z record (57 benches) becomes the Rust column of `docs/benchmarks-rust-v-cyrius.md`.
   - Record crates.io's reverse dependencies in the header table again (kiran 1.0.0 on 2026-12-18).
1. **Scaffold.**
   - `cargo clean` first: `target/` is **2.6 GB**, and `cyrius port` would move it into `rust-old/`. Commit.
   - `cyrius port --dry-run .`, then `cyrius port .` (at 6.7.20+ it no longer overwrites project docs, writes 0.1.0
     or leaves `bench` out; step 2 checks anyway).
   - Move by hand into `rust-old/`: `deny.toml`, `codecov.yml`, `rust-toolchain.toml`, `Makefile`,
     `scripts/bench-history.sh`, `scripts/version-bump.sh`, `bench-history.csv`, `BENCHMARKS.md`, the Rust
     workflows (`.github/workflows/ci.yml`, `release.yml`). Add `rust-old/LINES_OF_SOURCE.txt`; do not track
     `rust-old/Cargo.lock`.
2. **Check what the scaffold changed**, and restore from git anything it overwrote (bhava hit this at 6.7.18;
   fixed in 6.7.20, §10). Then:
   - **`CLAUDE.md`.** Keep this repo's process and translate its rules:
     - cleanliness becomes `cyrius fmt --check`, `lint`, `vet`, `doc --check` and `audit`;
     - `#[must_use]` becomes `#must_use` on pure functions;
     - "zero unwrap / panic" becomes "no abort path";
     - "Serialize + Deserialize, roundtrip tests" becomes "JSON codecs and a byte round-trip test for every type";
     - `#[non_exhaustive]` becomes "append-only members and the `_ =>` arm";
     - the DON'Ts: never touch `rust-old/`, no Rust in tooling, never widen a parity class, never commit
       `tests/golden/`;
     - Project Identity: language Cyrius, the pin, MSRV removed.
   - **Also restore:** the roadmap (rewritten for 2.x, §12), README, CHANGELOG, `.gitignore` (adding `build/`,
     `tests/golden/`), `docs/architecture/overview.md`.
   - **Keep `VERSION` at 1.1.0** until M8; the maintainer sets 2.0.0.
   - **ADRs** (tara has none yet, so they start at **001**): 001 the port and D1–D19 with the maintainer's acceptance;
     002 the divergence register (§4.3); 003 correct rounding and Rust's float semantics (D10); 004 JSON
     byte-compatible with 1.x (D6); 005 SSE's references: the model, the Fortran, trajectory parity and the pinned
     rows (D3, D11, P4).
3. **`cyrius.cyml`.**
   - `version = "${file:VERSION}"`, `cyrius = "6.7.21"` (D17), `[build] dce = true`.
   - `[deps] stdlib = […]`: the leaves the code calls (math, ganita, alloc, freelist, result, tagged, str, fmt, io,
     bayan, sakshi, log), each with a comment saying which module needs it, as bhava's manifest does;
     `[test] stdlib = ["assert", "bench"]`.
   - `[lib] modules = […]` in dependency order, each module appended as it lands (§4.1). No `src/` file includes
     another.
4. **The oracle** (`scripts/oracle/`, Python standard library plus MPFR through ctypes; `python3 -I -B`):
   - `mpfr_ref.py` (the binding and its self-checks), `golden.py` (the row format and codec), `digests.txt`;
   - `rustsrc.py` and `spec_facts.py` (D12): read `rust-old/` as text, record constants, tables, signatures, defaults
     and test names in `spec_facts.txt`;
   - `model/`: the Python model, one file per Rust module, transcribed before its Cyrius twin (D3);
   - `gen.py`: `--write` (tests/golden and the generated `constants.cyr`, `sse_data.cyr`), `--check`, `--digests`;
   - `libm_model.py`: glibc through ctypes, for class F (1) and P4, measured, never gated;
   - `cr_verify.py`: ganita's `_cr` tier (as tara calls it) against MPFR on the three targets;
   - `literals.py`: every float literal in `src/` against its spec counterpart's binary64 (D19);
   - `fortran/`: the fetch-and-hash of AMUSE's `src/amuse_sse/src/` at its pinned commit (and COSMIC's files for the
     rows above 100 M☉), the gfortran build, and `sse_ref.py`, which runs it over the grids and writes class F (2).
   - Beside them: `surface_parity.py`, `rust_test_ledger.py`, `upstream_ledger.py`, `scripts/gates.sh` (mastishk's
     shape), `scripts/bench-history.sh` (Cyrius twins only). Under D17's alternative (6.7.18), also
     `vendor_crmath.py` and `vendor_fmtf.py` (bhava's, re-pointed).
5. **Probes** (each a script and a recorded result in `docs/development/port-parity.md`):

   | # | Question | Method |
   |---|---|---|
   | P1 | Do the language forms tara needs compile and run on the three targets, and what do D19's array layouts cost? | f64 params, returns and struct fields; 3-value multi-return and an out-record; the private SSE blocks as a `*f64` field and as generated accessors, timed in an `hrdiag`-shaped loop; `TaraF32x3` inline; 1-based tables; the generated SSE table (static-data size); positional literals for the spec's hardest exponents (subnormal, 1e30-scale); enums with append-only members; a `Result` carrying a record pointer |
   | P2 | Is ganita's correctly rounded tier correct on every target over tara's arguments? (tara is its first port consumer) | `cr_verify.py --quick` over the argument ranges logged by the model, plus its own exhaustive-edge and random sweep (bhava's method); `powi` (`pow_cr` at integer n) against MPFR's x^n for every n tara uses, and n = 2 against `x·x` |
   | P3 | Do 1.x JSON documents read back and write the same bytes? | serde_json-shaped documents for all 26 types, written by the model's serializer (field order, enum names, serde_json's shortest digits, `null` for non-finite), through bayan's tree and `bayan_f64_to_json_serde` / `bayan_f32_to_json_serde` |
   | P4 | How far does correct rounding move SSE? | the model over the 1,056-row winds grid and the 966-row constant-mass grid, with MPFR and with glibc (`libm_model.py`); per-row type flips and max relative change in M, M_c, L, R; the 32 pinned rows against their tolerances (§3) |
   | P5 | What will SSE cost in Cyrius? | the model's transcendental calls per step and per function; ganita's `_cr` primitives timed on x86_64 ELF (bhava's P7 method: one pinned CPU, minimum of three processes) |
   | P6 | Does the Fortran reproduce the 32 pinned rows? | gfortran build at `-O0 -ffp-contract=off`; the rows and both grids; reported against the model. Also: how gfortran lowers each integer power the SSE Fortran uses (`x**n`, a chain of multiplies), against the correctly rounded x^n the port computes (D10); each n where they differ is a known cause of class F (2) residue |
   | P7 | Does Rust's f64 Display text come out right? | `bayan_f64_to_display` against the model's printer on hand-checked cases (0.0000001, 1e300, −0, NaN, ±inf, subnormals, the largest finite) — the error message's `{value}` (D7) |

6. **Verify the scaffold**: `cyrius build` of an empty `[lib]`, `cyrius test` of a trivial suite on the three
   targets, `gates.sh` green, `gen.py --check` and `spec_facts.py --check` green. Then the request to commit.

---

## 6. Parity policy

### 6.1 Classes

| Class | Tolerance | tara examples |
|---|---|---|
| **A, exact** | bit-identical; equal integers, codes and bytes | constants and the generated SSE tables; enum members and `kw` 0–15 ↔ `StellarType`; spectral class and subclass thresholds; luminosity class from log g; HR region; the MK string; validation outcomes and error Display text; JSON text; NaN and ±inf outcomes; the stellar type of every SSE row; **the integrator's step count and its radius-control iteration count** (`evolv.rs:552–564`, "radius control did not converge"), as jivanu's P10 counts pivots |
| **B, arithmetic** | **0 ulp** | `+ − × ÷ √` only (and `powi` at n = 2, which is `x·x`): apparent and absolute magnitude from a modulus, both Doppler shifts, thermal broadening, electron-scattering opacity, scale height, limb darkening, every bridge but `core_temp_to_cno_fraction`, the f32 narrowings |
| **C, transcendental** | **0 ulp** against MPFR in binary64 | every function with `pow`, `powi` (n ≠ 2), `exp`, `expm1`, `ln` or `log10`: Stefan–Boltzmann luminosity (`powi(4)`); the SSE fits (ZAMS, TMS, t_BGB, MS L and R, L_BGB, GB / CHeB / AGB relations); magnitudes from luminosity, the distance modulus and the bolometric correction (`log10`, then Horner); Kramers opacity, `effective_temperature` and the grey atmosphere (`pow`); `core_temp_to_cno_fraction` (`exp`); Planck radiance; line profiles; nuclear rates; `log_surface_gravity` |
| **D, iterative** | relative ≤ 1e-12 | none planned: every loop in 1.1.0 is deterministic, so it is class B, C or T |
| **T, trajectory** | every frame, bit for bit | `evolve` / `evolve_with` with winds (every step's t, dt, M, M_c, L, R, kw in the model's step log); `evolve_track`'s 40-age samples; `from_sse_ms` tracks |
| **F, functional (measured)** | none gated, except where a pinned 1.1.0 test says so | (1) every class B / C row against 1.1.0's bits as `libm_model.py` models glibc; (2) SSE against Hurley's Fortran (D3), over the 1,056 and 966-row grids; (3) the 32 pinned SSE rows' 1.1.0 values, against the oracle values that now gate them (§3, P4) |

- **A zero carries the reference's sign** in every class.
- **Never widen a class to make a row pass.** A failure is a port defect, an upstream defect (draft the issue) or a
  spec defect (the port does it right, with an ADR 002 row).
- **Test every branch point on both sides.** The tara-specific ones: every spectral-class temperature boundary ±1
  ulp; the luminosity-class log g thresholds; Z at 10⁻⁴ and 0.03 and outside them (SSE clamps); M at M_hook, M_HeF,
  M_FGB, the 100 M☉ coefficient edges and 200 M☉ (COSMIC's R_TMS extrapolation and its R_ZAMS floor near 245 M☉);
  τ at 0.95 and 0.99; ages exactly at t_MS, t_BGB, t_HeI, t_BAGB and remnant formation; η = 0 (the analytic path)
  against η > 0; mass ≤ 0, NaN mass, NaN Z, NaN or negative age (the zeroed MS state with a warning, CHANGELOG
  1.0.1); `StarBuilder` with NaN and ±inf in each field; Planck at hc/λkT ≈ 10⁻¹⁰ (the `exp_m1` branch) and at
  overflow; `temperature_to_bv` across the pole of the Ballesteros relation.

### 6.2 Functional parity with Rust

This proves "Rust is the functionality" without running Rust.
- **Surface parity.** `scripts/surface_parity.py` reads the spec record. Every `pub fn`, method, const, type, enum
  member and derive must have a counterpart or an ADR 002 row. Gated.
- **The Rust test ledger.** `scripts/rust_test_ledger.py` accounts for every one of the 212 tests (and the ignored doc
  block): ported into a `.tcyr` suite or folded into named golden rows. Gated at **212 of 212** at M8; a pending row
  fails the gate.
- **Invariants, in the model and the port:**
  - every SSE state is finite for finite inputs in range, with M ≥ M_c ≥ 0, L > 0, R > 0 for a luminous type;
  - every change of stellar type along a trajectory is one SSE allows: the model derives the table of transitions
    from `hrdiag` and `evolv1` at M0, and both implementations are checked against it;
  - mass never increases with winds on; with η = 0 it is the initial mass until the remnant forms;
  - `evolve_track` at each age equals `evolve_with` at that age within 1.1.0's stated agreement (type equal; ≤ 10⁻⁵
    low-mass, ≤ 2×10⁻³ massive; CHANGELOG 1.1.0), and is bit-identical between the model and the port;
  - every type's JSON round-trips to identical bytes, for every value its reader keeps.
- **Reference scenarios**: the Sun end to end (integration test), Torres (2010) bolometric corrections, the pp solar-
  core calibration and the pp / CNO crossover (≈ 16 MK at X = 0.34, ≈ 20.6 MK at X = 0.70), the 1.1.0 CHANGELOG's end
  states at Z = 0.02 (1–5 M☉ → 0.52–1.0 M☉ CO white dwarfs, 8 M☉ → ONe WD, 12–20 M☉ → neutron stars, 30–150 M☉ →
  7–17 M☉ black holes), and the Fortran's grids (D3).
- **Consumer shapes:** no Cyrius library calls tara yet, so these are the three examples' output and the viz
  structs' 1.x JSON that a soorat consumer reads (M7). Nothing in the port reads or builds prakash, ushma or kimiya
  (D5).

---

## 7. Milestones

**Every milestone ends with the full gate run** (`scripts/gates.sh`, mastishk's shape):
- `cyrius build` of `[lib]`; `distlib` and `distlib --check`; `deps --locked`; `literals.py --check`;
- `cyrius test` and `test --bounds`, warning-free, on x86_64 ELF, x86_64 PE (wine) and aarch64 (qemu), one at a time,
  with each target's parity summary compared (mastishk's `gates.sh`);
- `gen.py --check`, `spec_facts.py --check` while `rust-old/` exists, `mpfr_ref.py --check`, `cr_verify.py --quick`;
- surface parity and the test ledger;
- `cyrius bench` against the Rust record (measured, not gated);
- `vet`, `lint`, `fmt --check`, `doc --check`, `audit`; `coverage --exec` at 80 % or more;
- `fuzz --poison --bounds` on every reader of untrusted input: the JSON readers and `TARA_LOG`;
- the milestone's range-edge sweep (§6.1);
- the CHANGELOG and `state.md`.

| Milestone | Key work | Golden grid (minimum) |
|---|---|---|
| **M1 Foundation** | `mathx.cyr` (the `_cr` wrappers, `powi`, Rust's `max` / `min` / `clamp`); the generated constants; `TARA_ERR_*`, `TaraError` and its Display with Rust's f64 `{}`; logging; the JSON layer and owned arrays | each primitive over the model's logged argument ranges plus midpoints; the helpers over NaN, ±inf and ±0; every error text; P3's documents |
| **M2 Closed-form physics** | `Star`, `StarBuilder`, `SpectralClass`; classification; luminosity; atmosphere; spectral; nucleosynthesis; evolution; bridge; each type's codec | every function over its documented range and edges; class F (1) for each |
| **M3 SSE main sequence** | `sse_data.cyr`; ZAMS and TMS anchors; t_BGB and the MS lifetime; MS L and R with the hook; `ms_properties`; `lbgb`, `rgb_radius` | M ∈ [0.1, 250] × Z ∈ {10⁻⁴, 10⁻³, 0.004, 0.008, 0.02, 0.03} and the clamps; τ edges |
| **M4 SSE giant branch and timescales** | `zcnsts`' GB part and `zfuncs`; `star.f`'s timescales and characteristic luminosities; `mc_fraction_tms`, `hg_*`, `rgb_luminosity` | 1.1.0's verification shape: every zpars value at 7 metallicities, `star()` for 210 stars and 84 helium stars |
| **M5 `hrdiag` and constant-mass evolution** | `hrdiag` as a stateless evaluator; `timescales()`; `evolve_with` and `evolve_helium_star_with` at η = 0; `SseOptions` and its enums | the 966-row constant-mass grid (class C per row); the 16 pinned constant-mass rows, repaired to the oracle (gated) and measured against 1.1.0 (F (3)) |
| **M6 Winds integrator** | `evolv1` / `mlwind` / `deltat`; `evolve`; `SseModel`; `evolve_track`; the `star()` memo | the 1,056-row winds grid as trajectories (class T); the 16 pinned winds rows, repaired to the oracle (gated) and measured against 1.1.0 (F (3)); F (2) against the Fortran |
| **M7 soorat** | the five viz structs, `temperature_to_rgb`, `temperature_to_bv` (closed form), `from_sse_ms`, `from_star_blackbody`, their codecs | the f32 narrowings at ties; RGB across 1,000–40,000 K; tracks |
| **M8 Release 2.0.0** | the 11 integration tests and the doc test; the 3 examples as `docs/examples/*.cyr` + `.expected`; the ledger at 212 of 212; the surface diff at zero; `docs/benchmarks-rust-v-cyrius.md` with 57 twins; `docs/guides/migration-2.0.md` (ADR 002's register); `VERSION` 2.0.0 with the maintainer's word; the zugot recipe and `agnosticos/docs/applications/libs/tara.md` | the full corpus on the three targets |

**Order:** M1 → M2 → M3 → M4 → M5 → M6 → M7 → M8. M7 needs M3 (`from_sse_ms`) and M2, so it may run after M3 if
that helps; SSE's four steps are strictly in order. Each milestone splits into verified parts of about one module;
M6 splits further (`mlwind` / `deltat`; `evolv1`'s step loop; `SseModel` and `evolve_track`).

**Estimate.** The nearest siblings by size went from plan to 2.0.0 in about two days each: pramana (4,454 lines,
about 60 parts), mastishk (4,628 lines, about 39) and jivanu (3,174 lines, about 26), read from their tracking tables.
tara should land near them, about **40–70 verified parts**, weighted to SSE, plus a heavier M0 than theirs: the SSE
model is rebuilt from scratch and the Fortran built, and P4 must report before M3.

---

## 8. Rust → Cyrius mapping (types and idioms)

| Rust | Cyrius |
|---|---|
| `f64` param / return / field | `: f64` (§1.2) |
| `(f64, f64, f64)` return | `return (a, b, c);` received with `var a, b, c = f();` |
| `struct` with `pub` fields | `struct Tara…` passed by pointer; constructors fill an `out` record |
| unit `enum`, `#[non_exhaustive]` | `TARA_*` integer members, append-only; `_ =>` arm in every `match` |
| `TaraError` | `TARA_ERR_*` code + `TaraError { code, msg }` (D7) |
| `Result<T>` | value-form `Result` / code + out-pointer (§1.2) |
| `Option<T>` | presence flag + out-pointer; −1 sentinel for subclass |
| `Vec<T>` / `String` | owned record arrays / byte strings, fallible growth, `_drop` (D8) |
| `const [f64; N]` tables | generated `sse_data.cyr` (D11) |
| `x.powf(y)`, `exp`, `ln`, `log10`, `exp_m1` | `_tara_pow` … `_tara_expm1`, wrapping ganita's `_cr` tier (D10) |
| `x.powi(n)` | `_tara_powi`: correctly rounded x^n (ganita's `pow_cr`; `x·x` at n = 2) (D10) |
| `x.max(y)`, `min`, `clamp`, `is_nan`, `is_finite` | 6.7.21's `f64_max` / `f64_min` / `f64_clamp` / `f64_is_nan` / `f64_is_finite` (Rust's NaN rules) |
| `[f64; N]` / `[f32; 3]` fields | f64 blocks indexed 1-based / inline `TaraF32x3`, `TaraF64x3` records (D19) |
| `6.674_30e-11` | `0.0000000000667430`, checked by `literals.py` (D19) |
| closures | private functions |
| `tracing::warn!` etc. | `#ifdef TARA_LOGGING` + sakshi (D9) |
| `serde` derives | hand codecs on bayan (D6) |
| `#[must_use]` | `#must_use` |
| criterion bench | `.bcyr` twin |
| `#[test]` | `.tcyr` row, named by topic |

---

## 9. Performance expectations

- **What the siblings saw.** jivanu, the closest in kind, measured Cyrius / Rust at a median of **5.7×** (geometric
  mean 5.3×, from 1.9×) over its 27 benches (`jivanu/docs/benchmarks-rust-v-cyrius.md:15`); the others' records are
  in their own `docs/benchmarks-rust-v-cyrius.md`. Expect the same order for tara's arithmetic, more where `pow` is.
- **Closed-form functions** (1–45 ns in Rust): the cost of one correctly rounded primitive (kimiya's record:
  `cr_exp` 39 ns, `cr_expm1` 50 ns, `cr_log10` 77 ns, `cr_pow` 133 ns; `kimiya/docs/benchmarks-rust-v-cyrius.md:150–155`;
  ganita's tier is the same code, and P5 re-times it) wherever there is a transcendental. A twin that calls `pow` once
  cannot beat ~135 ns.
- **`powi` now costs a `pow`.** The 64 `powi` sites (D10) were a few multiplies in Rust; correctly rounded, each
  n ≠ 2 costs about what `pow` does. P5 counts them per step. A faster correctly rounded integer power (exact
  products carried in double-double, rounded once, with `pow_cr` as the fallback) is a later optimization, gated by
  the same rows.
- **SSE fits** (58 ns – 4 µs in Rust): dominated by `pow`. P5's call counts × the primitives' cost give a floor for
  each twin before it is written.
- **The winds integrator** (≈ 1.4 µs per step in Rust; 1.3–1.7 ms for late-phase `evolve`): the largest expected
  slowdown, because every step re-evaluates `star()` and `hrdiag`, which are `pow`-heavy. P5 gives the figure; if it
  is large, 1.1.0's own roadmap item (split `star()` into its initial-mass and current-mass parts) becomes the first
  2.1 work, with bit-identical results gated by the class T corpus.
- Speed is never gated. A claim of a speedup carries its numbers in the CHANGELOG and in
  `docs/benchmarks-rust-v-cyrius.md` (bhava's method: minimum of three runs on one pinned core, read against a floor).

---

## 10. Upstream requests and the ledger (seed)

Each row gets a local stand-in marked `UPSTREAM(Ln)` and a drafted issue, or an addendum to an open one; none blocks
the port. Before a draft is filed, the target is checked for the same ask (open and archived issues, CHANGELOG,
pending sibling drafts). Checked against `cyrius/docs/development/issues/` (57 open) and `archived/` on 2026-12-18.

| # | Upstream | Request | Existing issue | Stand-in | Status |
|---|---|---|---|---|---|
| L1 | cyrius (compiler) | a fixed-size array field type (`a: f64[78]` inside a struct) | P/2026-12-02-inline-fixed-array-struct-fields (mastishk's), shipped in 6.7.22 | none: named fields (D19, P1), the fastest layout, which tara keeps | resolved: 6.7.22 |
| L2 | cyrius (compiler) | f32 returns (`fn f(): f32`) | I/2026-11-15-f32-returns-consts-and-f16 (soorat's), archived | out-records for the soorat helpers (D19), at M7. They stay: 2.0.0's functions are called that way, and a colour is three values | resolved: 6.7.23 |
| L3 | cyrius (compiler) | `#inline` for small helpers with a pointer parameter | I/2026-11-11-inline-refuses-small-numeric-helpers, archived | plain calls; measured. P1's accessor calls cost 3.2×, and named fields avoid them | resolved: 6.7.23 |
| L4 | cyrius (compiler) | more than three return values | none: a documented limit (G, Multi-Return) | an out-record for `rgamma_coeffs` | not filed unless the maintainer wants it |
| L5 | cyrius (lexer) | exponent-form float literals | none: deliberately refused with a clear error since 6.7.20 (I/2026-11-16-exponent-literal-diagnostic-never-says-exponent, archived) | positional literals, `literals.py --check` | not filed: a design choice |
| L6 | ganita | `pow_cr(sNaN, ±0)` and `pow_cr(1, sNaN)` answer 1, not a quiet NaN (found by P2) | fixed in ganita 1.5.1 (2026-12-18), which cyrius 6.7.24 has | none: tara never makes a signalling NaN | resolved: ganita 1.5.1; `cr_verify.py` holds it |

**Resolved upstream at 6.7.21, so no stand-in at the pin** (each would have been a row with a stand-in at 6.7.18, the
alternative D17 did not take): a correctly rounded math tier (ganita 1.3.0+, in the stdlib from 6.7.19); serde_json's
shortest float text and Rust's `{}` (bayan 1.11.3+, 6.7.19); `cyrius port` overwriting project docs and omitting
`bench` (fixed 6.7.20); NaN-correct `min` / `max` and `is_nan` / `copysign` / `total_cmp` (6.7.21); the exponent
literal's misleading diagnostic (6.7.20); untyped f64 closure captures
(I/2026-11-15-closure-captured-f64-is-untyped-in-arithmetic, archived).

---

## 11. Risks

| Risk | Effect | Handling |
|---|---|---|
| Correct rounding moves SSE trajectories (§3) | pinned rows move from their 1.1.0 values; step counts differ from 1.1.0 | P4 measures it at M0, before any Cyrius code; the rows take the oracle's values and ADR 002 records any that moved past its 1.1.0 tolerance; a tolerance is never widened |
| `pow` cost in the integrator (§9) | late-phase `evolve` several × slower than Rust | P5 predicts; measured, not gated; the `star()` split is 2.1's first work if needed |
| Rebuilding the SSE model | M0 is long; the model can share a misreading with the port | the model is written from the Rust text before the port; the Fortran (D3) and the 32 pinned rows catch a shared misreading |
| The Python model is slow (MPFR per `pow` × thousands of steps × ~2,000 grid rows) | `gen.py --check` takes long in every gate | cache the trajectory corpus by the model's source digest; `--check` re-runs only what changed; P5 times it |
| gfortran's integer powers or its own rounding differ from 1.1.0's | Fortran rows disagree with the model for reasons other than a misreading | P6 records each lowering; class F (2) is measured, never gated |
| tara is the first port on 6.7.21 and the first consumer of ganita's `_cr` tier | an upstream defect found by tara alone | P2 at M0, before any module; an `UPSTREAM` row, a drafted issue to ganita and a local stand-in if it fails |
| D19's array layout in the hot SSE loops | accessor calls that `#inline` refuses | P1 times both layouts in an `hrdiag`-shaped loop before M3 |
| The SSE Fortran's terms | the package states no licence of its own, only a citation request | fetched and hashed at a pinned AMUSE commit, never committed; Hurley, Pols & Tout (2000) cited in ADR 005 and the README (D3) |
| `cyrius port` overwrites project docs (fixed in 6.7.20; under D17's alternative, 6.7.18, it still does) | lost CLAUDE.md / roadmap | §5 step 2 checks, and restores from git |
| Rust's f64 `{}` text | the error message differs from 1.1.0 | P7 and class A rows on every validation path |
| Static-data size of the SSE tables | the compiler's advisory (above 131,072 B; tara's tables are about 3 KB) | P1 measures it |

---

## 12. After 2.0.0

**Reordered on 2026-12-19, at the maintainer's word**: what is left is in the [roadmap](roadmap.md), in windows from 2.3.x to 2.14.x, with no 3.x
(they were 2.2.x to 2.13.x until 2.2.0, on 2026-12-24, moved them up by one). This section stays as the plan first had it.

The roadmap is rewritten for 2.x at M0 (§5 step 2). Its backlog is 1.1.0's "Carried to the Cyrius port" section, in
this order unless the maintainer reorders it:
- **2.0.x**: the post-release audit every sibling needed; then the maintainer deletes `rust-old/` once
  `spec_facts.py --tools` runs green without it.
- **2.1.0, the first work after the port is complete**: the three bridges kept by D5: `optics` (prakash), `thermal`
  (ushma), `nuclear` (kimiya), each with an ADR that says what it carries, its golden rows and a bridge-only bundle.
  Before each, a probe builds tara's bundle with the sibling's at tara's pin (the siblings pin 6.7.18, tara 6.7.21)
  and checks for duplicate names, as bhava's P9 / P12 did.
- **2.1.1** (the maintainer, 2026-12-18; it was part of 2.1): the faster wind integration (`star()` split), with
  the class T corpus proving bit-identical results.
- **2.2**: SSE `mrenv` (convective envelope) and spin / magnetic braking; the alternative winds (Bloecker 1995,
  Vink et al. 2001, Nugis & Lamers 2000, de Jager et al. 1988) as `SseOptions` choices, SSE's own remaining the
  default; Gamow-form pp / CNO rates with screening (an ADR, and new golden rows).
- **2.3**: remnants (Fryer et al. 2012 rapid / delayed, pair instability, Cummings et al. 2018 IFMR,
  metallicity-dependent boundaries).
- **3.x**: binary evolution (BSE, RLOF, common envelope, kicks) and population tools (IMF sampling, isochrones,
  extinction), compact-object structure, synthetic photometry, chemical yields, then the "Future" list.

Each model change lands with its own ADR, its own golden rows and its benchmark numbers.

---

## 13. Tracking

- `docs/development/state.md`: each part's status, gate output and the commit the maintainer made.
- `docs/development/port-parity.md`: the probes' records, the classes' row counts, class F reports.
- `docs/development/rust-test-ledger.md` (generated by `rust_test_ledger.py`).
- `docs/benchmarks-rust-v-cyrius.md`: twins as they land.
- `CHANGELOG.md`: a 2.0.0 entry built up milestone by milestone, with a **Breaking** section and the migration guide.

---

## 14. Decision record

- **2026-12-18**: the maintainer accepted D1–D19 ("Accept all") with D5 changed to keep `optics`, `thermal` and
  `nuclear` as reserved bridges to prakash, ushma and kimiya. gfortran 16.2.1 is installed ("Fortran is present"),
  and D3's source is AMUSE's copy of Hurley's SSE package. The maintainer added the same day that kimiya, prakash and
  ushma are ported but not needed for the port, and their bridges come after the port is complete (D5, §12).
- **2026-12-18, the accuracy standard**: "Accuracy is the standard for the port, port transfer of rust is in
  functionalities and features if items need repair for oracle we will do it." Applied here: `powi` becomes correctly
  rounded (D10, changed from transcribing `__powidf2`), and the 32 pinned SSE rows take the oracle's values, with
  1.1.0's measured (§3).
- **2026-12-18, what M0 was left to settle**: the AMUSE and COSMIC commits are pinned (ADR 005); D19's layout is above;
  and P4 found that correct rounding moves no pinned row past its 1.1.0 tolerance (worst 6.5e-13 against 1e-9).
- **2026-12-18, the start**: the maintainer opened M0 ("lets begin the porting of the project"), which settles D18. Part
  1 (steps 0–3) is recorded in `state.md`.
- **2026-12-18, M0 is complete**: the scaffold, the oracle, probes P1–P7, the ledgers and the gates. `mc_fraction_tms`
  moved to M4 and `timescales` to M5, because of what they call (§4.1), and no upstream draft was needed (§10).
- **2026-12-18, D19's layout** (P1): the private SSE blocks become named fields, not `*f64` blocks or accessors.
- **2026-12-18, the port is complete**: M1 to M8 are done, with 360 of 360 public items and 212 of 212 tests. `VERSION` is 2.0.0 on the
  maintainer's word ("Set 2.0.0").
