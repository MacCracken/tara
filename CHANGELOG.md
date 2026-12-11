# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/).

## [1.1.0] — Unreleased

Final Rust release: Tara is being ported to Cyrius. The remaining roadmap items move to the port's backlog.

### Added

- **Complete SSE single-star evolution.** `sse::evolve` now follows a star from the ZAMS to its remnant, through every Hurley, Pols & Tout (2000) stellar type. It is a line-by-line port of Hurley's `star.f` and `hrdiag.f`, plus the giant-branch parts of `zcnsts.f` and `zfuncs.f`. New submodules `sse::{tables, giant, track, hrdiag}` (private) keep the Fortran's 1-based array numbering so they can be checked against the source. Coverage:
  - Giant branch: luminosity from the SSE age–luminosity relation (`lgbtf`) with GB timescales, replacing the 1.0.x power-law placeholder.
  - Core helium burning: L_HeI, L_ZAHB, R_ZAHB, R_min, low-mass horizontal branch, intermediate-mass blue loops and high-mass blue-then-red phases (`tblf`).
  - Early and thermally pulsing AGB, with the second dredge-up at the first thermal pulse and an approximate third dredge-up.
  - Naked helium stars (types 7–9) and the helium white dwarfs, CO/ONe white dwarfs, neutron stars, black holes and massless remnants that follow.
  - Core-mass growth on the HG, GB, CHeB and AGB. M_c,BGB comes from `mcheif`/`mcagbf` above M_HeF, which replaces the 1.0.1 approximation.
  - HG radius above M_FGB from R_min and the blue-loop blend.
  - SSE's small-envelope perturbation of L and R near the end of giant phases.
- `sse::StellarType`: Hurley's 16 types (`kw` 0–15), with `kw()`, `from_kw()` and `phase()`.
- `sse::SseOptions` for remnant and cooling choices, defaulting to Hurley's `evolve.in`:
  - `WhiteDwarfCooling`: Mestel / modified Mestel.
  - `NsBhMass`: Hurley 2000 / Belczynski 2002.
  - `WhiteDwarfMass`: core mass / HPE95 IFMR.
  - `max_neutron_star_mass` (3 M☉).
- `sse::evolve_with`, `sse::evolve_helium_star(_with)`.
- `sse::timescales` returning `SseTimescales`: t_MS, t_BGB, t_HeI, t_BAGB, first thermal pulse, remnant formation, characteristic luminosities and core masses.
- `sse::SseModel`: computes the ~80 metallicity coefficients once and evolves many stars of that Z.
- `StellarState` gains `stellar_type`, `mass_solar` and `core_mass_solar`. They are `#[serde(default)]`, so 1.0.x JSON still deserialises.
- `SsePhase` gains `AsymptoticGiantBranch`, `NakedHelium` and `MasslessRemnant`; the enum is `#[non_exhaustive]`.
- R_TMS above 200 M☉ at Z < 0.0008 is extrapolated linearly, as in COSMIC, and floored at R_ZAMS because the extrapolated line itself turns negative near 245 M☉.

### Changed

- **`sse::evolve` is SSE at constant mass.** Winds are not modelled, so stars keep their initial mass until they become remnants. As a consequence, AGB cores grow to min(M, M_c,max):
  - Stars above ~1.44 M☉ end in supernovae, and those with M_c,BAGB < 1.6 M☉ (≈1.4–6 M☉ at solar Z) leave massless remnants.
  - White dwarfs from the AGB carry the full core mass. `WhiteDwarfMass::Hpe1995` gives empirical masses.
  - 1.0.x instead assigned WD/NS/BH from fixed initial-mass thresholds.
- `sse::hg_luminosity`, `hg_radius` and `rgb_luminosity` now use the SSE formulas: L_HeI and the R_min blend above M_FGB, and `lgbtf` on the giant branch.
- `sse::tms_radius` now matches SSE exactly up to 200 M☉: the two extra R_ZAMS floors from 1.0.x are removed. Their effect was ≤ 9×10⁻⁶.
- `sse::mc_fraction_tms` shares the `mctmsf` implementation; its output is unchanged.
- The 1.0.1 giant-branch coefficient arrays are now derived from the single `xg` table instead of being repeated.

### Verification

The port was checked against an independent line-by-line Python transcription of Hurley's SSE (`zcnsts.f`, `zfuncs.f`, `star.f`, `hrdiag.f`, `evolv1.f`). That transcription was in turn checked against an interpreter that runs the original Fortran source text.

- **Coefficients and functions:** every `zpars` value at 7 metallicities, every `star()` timescale, luminosity and GB parameter for 210 stars and 84 helium stars, and ~30 zfuncs agree to ≤ 6×10⁻¹⁶ relative. The one exception is the R_TMS floor described above.
- **Full evolution:** compared against SSE's own time-stepped `evolv1` at 966 target ages spanning every phase (Z ∈ {10⁻⁴, 10⁻³, 0.02, 0.03}, M = 0.5–250 M☉). 823 rows agree in type, M, M_c, L and R to 10⁻⁹.
  - Most of the rest are `evolv1` time-step artefacts that the stateless evaluator does not reproduce. `evolv1` forms remnants at the end of a step rather than at the exact moment, which shifts white-dwarf and neutron-star cooling ages by ~0.01 Myr. It also resets the age at core-helium-burning entry for low-mass stars, and maps the age at the helium-star transition from the step time. Re-evaluating at the step-shifted ages reproduces those rows to ~10⁻⁹.
  - The remainder are two deliberate differences: massless remnants report M_c = 0 (SSE leaves 1.44), and the R_TMS floor at 250 M☉, Z = 10⁻⁴, where SSE gives a negative radius.
- 16 of the matching rows are pinned as regression tests (`evolve_matches_sse_reference`), covering the GB, low-, intermediate- and high-mass CHeB, EAGB, TP-AGB, HG, neutron stars and black holes.

### Performance

Same-binary A/B against the published `tara` 1.0.0 (rustc 1.100.1, criterion 0.8.2, one run, with an unchanged control at ×1.00). The 1.1.0 numbers buy the full SSE model in place of 1.0.x placeholders. `SseModel` removes most of the cost when many stars share one metallicity.

| Benchmark | 1.0.0 | 1.1.0 | Note |
|---|---:|---:|---|
| `sse::ms_properties` | 456 ns | 470 ns | unchanged |
| `sse::evolve`, main sequence | 489 ns | 1919 ns | ~1.6 µs builds the metallicity coefficients (`SseModel::new`) |
| `SseModel::evolve`, main sequence | 497 ns | 493 ns | coefficients reused; MS fast path skips `star()` |
| `sse::evolve`, giant branch | 264 ns | 2496 ns | real GB timescales, `lgbtf`, core mass, envelope perturbation |
| `SseModel::evolve`, giant branch | 264 ns | 1022 ns | |
| `sse::evolve`, late AGB | 262 ns | 2853 ns | |
| `sse::hg_luminosity` | 114 ns | 2110 ns | builds the coefficients per call (L_HeI above M_FGB) |
| `sse::rgb_luminosity` | 81 ns | 2127 ns | builds the coefficients per call (`lgbtf`) |

New benchmarks: `sse_evolve_{core_he_burning, tp_agb, white_dwarf, helium_star}`, `sse_timescales`, `sse_model_new`, `sse_model_evolve_{ms, core_he_burning}`.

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
