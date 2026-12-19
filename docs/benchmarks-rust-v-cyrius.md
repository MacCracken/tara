# Benchmarks: Rust 1.1.0 against the Cyrius port

The Rust column is tara 1.1.0's own record: 57 criterion benches, recorded 2026-12-11T23:08:14Z and copied as text from
`rust-old/bench-history.csv`. No Rust is built or run for this file (ADR 001). Each Cyrius twin lands with its module
(port plan §9). Speed is measured, never gated; a claim of a speedup carries its numbers here and in the CHANGELOG.

**The Rust column is indicative.** The host varied by up to about 1.7× between runs that day (CHANGELOG 1.1.0,
Performance).

**Method for the twins**: the minimum of three runs on one pinned core, with nothing else running, read against a floor
(the same loop with no call).

Figures are ns per call. "—" is a twin not yet landed. The 44 twins of M2 to M5 (2026-12-18, `tests/physics.bcyr` and
`tests/sse.bcyr`) are the least of three runs on one core, less the 2.8 and 2.6 ns of a call that only reads its argument, at
a load average of 6 to 7 on 16 threads from another session's work, so read them as upper values. Most of each is its
correctly rounded primitives, as the plan's §9 expects. One `log10`, `pow` or `powi` is about 80 to 140 ns here, where Rust's
`powi` is two to four multiplications.
- `pseudo_voigt_profile` makes ten such calls. `star_new` and `star_builder` make none: theirs is validation, and records passed
  through memory.
- The SSE twins take 5 to 21 times 1.1.0's time. The six that need the giant branch, from `sse_hg_luminosity` to the two
  evolutions at constant mass, first make the 92 coefficients of a metallicity, which is most of their 27 to 36 µs; `SseModel`
  (M6) keeps them.

| Bench | Rust 1.1.0 | spread | Cyrius |
|---|---:|---:|---:|
| `star_new` | 34 | ± 6 | 69 |
| `star_builder` | 35 | ± 3 | 74 |
| `stellar_mass_to_mu` | 1 | ± 0 | 1 |
| `temperature_to_peak_wavelength` | 1 | ± 0 | 2 |
| `surface_gravity_to_limb_darkening` | 1 | ± 0 | 6 |
| `composition_to_lifetime_scale` | 1 | ± 0 | 5 |
| `core_temp_to_cno_fraction` | 8 | ± 0 | 17 |
| `luminosity_class_to_abs_magnitude` | 0 | ± 0 | 3 |
| `luminosity_from_radius_temp` | 1 | ± 0 | 143 |
| `absolute_bolometric_magnitude` | 6 | ± 0 | 87 |
| `distance_modulus` | 11 | ± 1 | 85 |
| `bolometric_correction` | 12 | ± 1 | 112 |
| `bolometric_correction_cool` | 14 | ± 1 | 107 |
| `bolometric_correction_hot` | 14 | ± 1 | 117 |
| `effective_temperature` | 18 | ± 1 | 146 |
| `log_surface_gravity` | 12 | ± 1 | 87 |
| `grey_atmosphere_temperature` | 15 | ± 1 | 281 |
| `kramers_opacity` | 14 | ± 0 | 145 |
| `mass_luminosity` | 10 | ± 1 | 140 |
| `main_sequence_lifetime` | 11 | ± 0 | 148 |
| `evolutionary_phase` | 15 | ± 1 | 160 |
| `planck_radiance_nm` | 10 | ± 0 | 211 |
| `doppler_shift` | 1 | ± 0 | 6 |
| `gaussian_profile` | 8 | ± 3 | 61 |
| `pseudo_voigt_profile` | 45 | ± 5 | 1,298 |
| `pp_chain_rate` | 2 | ± 0 | 146 |
| `cno_cycle_rate` | 17 | ± 1 | 146 |
| `triple_alpha_rate` | 9 | ± 3 | 337 |
| `sse_zams_luminosity` | 58 | ± 12 | 1,194 |
| `sse_zams_radius` | 101 | ± 10 | 1,218 |
| `sse_zams_properties` | 220 | ± 43 | 2,564 |
| `sse_t_bgb` | 67 | ± 20 | 315 |
| `sse_ms_lifetime` | 88 | ± 23 | 772 |
| `sse_tms_luminosity` | 71 | ± 25 | 892 |
| `sse_tms_radius` | 206 | ± 68 | 1,918 |
| `sse_ms_properties` | 901 | ± 163 | 8,716 |
| `sse_lbgb` | 109 | ± 5 | 877 |
| `sse_hg_luminosity` | 3,710 | ± 160 | 27,346 |
| `sse_hg_radius` | 3,989 | ± 154 | 29,828 |
| `sse_rgb_luminosity` | 3,757 | ± 221 | 27,284 |
| `sse_rgb_radius` | 183 | ± 15 | 1,394 |
| `sse_evolve` | 19,456 | ± 912 | — |
| `sse_evolve_core_he_burning` | 1,277,896 | ± 65,239 | — |
| `sse_evolve_tp_agb` | 1,708,797 | ± 93,799 | — |
| `sse_evolve_white_dwarf` | 1,295,295 | ± 369,150 | — |
| `sse_evolve_helium_star` | 5,233 | ± 1,516 | — |
| `sse_timescales` | 4,214 | ± 653 | 29,218 |
| `sse_model_new` | 2,613 | ± 259 | — |
| `sse_evolve_constant_mass_core_he_burning` | 4,952 | ± 325 | 36,132 |
| `sse_evolve_constant_mass_white_dwarf` | 3,000 | ± 508 | 30,012 |
| `sse_model_evolve_track_40_ages` | 1,561,634 | ± 131,117 | — |
| `sse_model_evolve_ms` | 10,648 | ± 946 | — |
| `sse_model_evolve_core_he_burning` | 845,759 | ± 110,712 | — |
| `soorat_temperature_to_bv` | 6 | ± 0 | — |
| `soorat_temperature_to_bv_hot` | 6 | ± 0 | — |
| `soorat_temperature_to_rgb` | 16 | ± 0 | — |
| `soorat_star_viz_from_star` | 44 | ± 5 | — |

## Cyrius only: the primitives

`tests/mathx.bcyr`. criterion has no twin for these, because 1.1.0 called glibc. They are the floor under every formula that
calls them.

| Primitive | ns a call, least of 15 windows | less the loop's floor |
|---|---:|---:|
| `_tara_exp` | 48.5 | 43.7 |
| `_tara_expm1` | 55.2 | 50.4 |
| `_tara_ln` | 61.7 | 57.0 |
| `_tara_log10` | 82.5 | 77.7 |
| `_tara_pow` | 140.0 | 135.2 |
| `_tara_powi(x, 5)` | 140.0 | 135.2 |
| `_tara_powi(x, 2)` | 6.0 | 1.2 |
| `_tara_max` | 7.3 | 2.6 |

Recorded 2026-12-18 by `scripts/bench-history.sh` on x86_64 ELF, at a load average of 6 to 7 on 16 threads from another
session's work, so read them as upper values. P5 timed the same functions, also under load, at 46 (`exp`), 57 (`ln`), 82
(`log10`) and 151 (`pow`) ns ([port-parity.md](development/port-parity.md)).

## Cyrius only: JSON

`tests/json.bcyr`. 1.1.0 benched no serde, so there is no Rust figure to set these against.

| Operation | ns a call, least of 15 windows |
|---|---:|
| write an f64 of about 17 digits | 1,139 |
| read a document that is one f64 of 16 digits | 274 |
| write an error with a 46-byte message | 263 |
| read it back | 566 |

Recorded 2026-12-18 at a load average of 6 to 7 on 16 threads from another session's work, so read them as upper values. The
f64's cost is bayan's shortest-digits printer; a document's cost is mostly its numbers.
