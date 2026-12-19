# Benchmarks: Rust 1.1.0 against the Cyrius port

The Rust column is tara 1.1.0's own record: 57 criterion benches, recorded 2026-12-11T23:08:14Z and copied as text from
`rust-old/bench-history.csv`. No Rust is built or run for this file (ADR 001). Each Cyrius twin lands with its module
(port plan §9). Speed is measured, never gated; a claim of a speedup carries its numbers here and in the CHANGELOG.

**The Rust column is indicative.** The host varied by up to about 1.7× between runs that day (CHANGELOG 1.1.0,
Performance).

**Method for the twins**: the minimum of three runs on one pinned core, with nothing else running, read against a floor
(the same loop with no call).

Figures are ns per call. All 57 of 1.1.0's benches have their twins (2026-12-18, `tests/physics.bcyr` and `tests/sse.bcyr`). Each is
the least of three runs on one core, less the 3.1 and 3.7 ns of a call that only reads its argument, at a load average of 20 to 24
on 16 threads from another session's work, so read them as upper values. Most of each is its correctly rounded primitives, as the
plan's §9 expects. One `log10`, `pow` or `powi` is about 92 to 158 ns here, where Rust's `powi` is two to four
multiplications.
- `pseudo_voigt_profile` makes ten such calls. `star_new` and `star_builder` make none: theirs is validation, and records passed
  through memory.
- The SSE twins take 5 to 23 times 1.1.0's time. `sse_model_new` makes the 92 coefficients of a metallicity in 22 µs, and so does
  each function that takes a `z` and needs the giant branch: keep a `TaraSseModel` for many stars of one metallicity.
- A star followed with winds to its late phases takes 9.8 to 16.1 ms, 8 to 17 times 1.1.0's; P5 had
  predicted 9 to 14 ms. A track of 40 ages costs about what its last age does.

| Bench | Rust 1.1.0 | spread | Cyrius |
|---|---:|---:|---:|
| `star_new` | 34 | ± 6 | 78 |
| `star_builder` | 35 | ± 3 | 87 |
| `stellar_mass_to_mu` | 1 | ± 0 | 2 |
| `temperature_to_peak_wavelength` | 1 | ± 0 | 3 |
| `surface_gravity_to_limb_darkening` | 1 | ± 0 | 9 |
| `composition_to_lifetime_scale` | 1 | ± 0 | 6 |
| `core_temp_to_cno_fraction` | 8 | ± 0 | 20 |
| `luminosity_class_to_abs_magnitude` | 0 | ± 0 | 4 |
| `luminosity_from_radius_temp` | 1 | ± 0 | 160 |
| `absolute_bolometric_magnitude` | 6 | ± 0 | 96 |
| `distance_modulus` | 11 | ± 1 | 96 |
| `bolometric_correction` | 12 | ± 1 | 126 |
| `bolometric_correction_cool` | 14 | ± 1 | 121 |
| `bolometric_correction_hot` | 14 | ± 1 | 131 |
| `effective_temperature` | 18 | ± 1 | 163 |
| `log_surface_gravity` | 12 | ± 1 | 99 |
| `grey_atmosphere_temperature` | 15 | ± 1 | 322 |
| `kramers_opacity` | 14 | ± 0 | 172 |
| `mass_luminosity` | 10 | ± 1 | 170 |
| `main_sequence_lifetime` | 11 | ± 0 | 173 |
| `evolutionary_phase` | 15 | ± 1 | 186 |
| `planck_radiance_nm` | 10 | ± 0 | 248 |
| `doppler_shift` | 1 | ± 0 | 7 |
| `gaussian_profile` | 8 | ± 3 | 73 |
| `pseudo_voigt_profile` | 45 | ± 5 | 1,542 |
| `pp_chain_rate` | 2 | ± 0 | 172 |
| `cno_cycle_rate` | 17 | ± 1 | 170 |
| `triple_alpha_rate` | 9 | ± 3 | 385 |
| `sse_zams_luminosity` | 58 | ± 12 | 1,313 |
| `sse_zams_radius` | 101 | ± 10 | 1,366 |
| `sse_zams_properties` | 220 | ± 43 | 2,836 |
| `sse_t_bgb` | 67 | ± 20 | 348 |
| `sse_ms_lifetime` | 88 | ± 23 | 848 |
| `sse_tms_luminosity` | 71 | ± 25 | 980 |
| `sse_tms_radius` | 206 | ± 68 | 2,132 |
| `sse_ms_properties` | 901 | ± 163 | 9,802 |
| `sse_lbgb` | 109 | ± 5 | 944 |
| `sse_hg_luminosity` | 3,710 | ± 160 | 29,700 |
| `sse_hg_radius` | 3,989 | ± 154 | 39,831 |
| `sse_rgb_luminosity` | 3,757 | ± 221 | 35,390 |
| `sse_rgb_radius` | 183 | ± 15 | 1,961 |
| `sse_evolve` | 19,456 | ± 912 | 219,104 |
| `sse_evolve_core_he_burning` | 1,277,896 | ± 65,239 | 10,191,996 |
| `sse_evolve_tp_agb` | 1,708,797 | ± 93,799 | 13,117,996 |
| `sse_evolve_white_dwarf` | 1,295,295 | ± 369,150 | 15,903,996 |
| `sse_evolve_helium_star` | 5,233 | ± 1,516 | 42,934 |
| `sse_timescales` | 4,214 | ± 653 | 33,834 |
| `sse_model_new` | 2,613 | ± 259 | 21,738 |
| `sse_evolve_constant_mass_core_he_burning` | 4,952 | ± 325 | 45,031 |
| `sse_evolve_constant_mass_white_dwarf` | 3,000 | ± 508 | 34,641 |
| `sse_model_evolve_track_40_ages` | 1,561,634 | ± 131,117 | 16,068,996 |
| `sse_model_evolve_ms` | 10,648 | ± 946 | 184,272 |
| `sse_model_evolve_core_he_burning` | 845,759 | ± 110,712 | 9,790,996 |
| `soorat_temperature_to_bv` | 6 | ± 0 | 25 |
| `soorat_temperature_to_bv_hot` | 6 | ± 0 | 25 |
| `soorat_temperature_to_rgb` | 16 | ± 0 | 189 |
| `soorat_star_viz_from_star` | 44 | ± 5 | 367 |

## Cyrius only: the primitives

`tests/mathx.bcyr`. criterion has no twin for these, because 1.1.0 called glibc. They are the floor under every formula that
calls them.

| Primitive | ns a call, least of 15 windows | less the loop's floor |
|---|---:|---:|
| `_tara_exp` | 55.0 | 49.6 |
| `_tara_expm1` | 62.6 | 57.1 |
| `_tara_ln` | 69.3 | 63.8 |
| `_tara_log10` | 92.0 | 86.5 |
| `_tara_pow` | 158.0 | 152.5 |
| `_tara_powi(x, 5)` | 158.0 | 152.5 |
| `_tara_powi(x, 2)` | 6.7 | 1.3 |
| `_tara_max` | 8.5 | 3.1 |

Recorded 2026-12-18 by `scripts/bench-history.sh` on x86_64 ELF, at a load average of 20 to 24 on 16 threads from another
session's work, so read them as upper values. P5 timed the same functions, also under load, at 46 (`exp`), 57 (`ln`), 82
(`log10`) and 151 (`pow`) ns ([port-parity.md](development/port-parity.md)).

## Cyrius only: JSON

`tests/json.bcyr`. 1.1.0 benched no serde, so there is no Rust figure to set these against.

| Operation | ns a call, least of 15 windows |
|---|---:|
| write an f64 of about 17 digits | 1,288 |
| read a document that is one f64 of 16 digits | 314 |
| write an error with a 46-byte message | 313 |
| read it back | 638 |

Recorded 2026-12-18 at a load average of 20 to 24 on 16 threads from another session's work, so read them as upper values. The
f64's cost is bayan's shortest-digits printer; a document's cost is mostly its numbers.
