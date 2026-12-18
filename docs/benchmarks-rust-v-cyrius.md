# Benchmarks: Rust 1.1.0 against the Cyrius port

The Rust column is tara 1.1.0's own record: 57 criterion benches, recorded 2026-12-11T23:08:14Z and copied as text from
`rust-old/bench-history.csv`. No Rust is built or run for this file (ADR 001). Each Cyrius twin lands with its module
(port plan §9). Speed is measured, never gated; a claim of a speedup carries its numbers here and in the CHANGELOG.

**The Rust column is indicative.** The host varied by up to about 1.7× between runs that day (CHANGELOG 1.1.0,
Performance).

**Method for the twins**: the minimum of three runs on one pinned core, with nothing else running, read against a floor
(the same loop with no call).

Figures are ns per call. "—" is a twin not yet landed. The 28 twins of M2 (2026-12-18, `tests/physics.bcyr`) are the least of three
runs on one core, less the 3.8 ns of a call that only reads its argument, at a load average of 23 to 30 on 16 threads from
another session's work, so read them as upper values. Most of each is its correctly rounded primitives, as the plan's §9
expects: one `log10`, `pow` or `powi` is about 100 to 160 ns here, and `pseudo_voigt_profile` makes ten such calls, where Rust's
`powi` is two to four multiplications. `star_new` and `star_builder` make none: theirs is validation, and records passed through
memory.

The ten twins of M3 (2026-12-18, `tests/sse.bcyr`) were timed the same way, less a floor of 6.2 ns, at a load average of 21 to 32.
They are 6 to 32 times 1.1.0's, because nearly all of an SSE fit is `pow`: the main-sequence state of the Sun,
`sse_ms_properties`, makes more than sixty correctly rounded calls (P5 put its floor at 8.8 µs).

| Bench | Rust 1.1.0 | spread | Cyrius |
|---|---:|---:|---:|
| `star_new` | 34 | ± 6 | 81 |
| `star_builder` | 35 | ± 3 | 85 |
| `stellar_mass_to_mu` | 1 | ± 0 | 1 |
| `temperature_to_peak_wavelength` | 1 | ± 0 | 2 |
| `surface_gravity_to_limb_darkening` | 1 | ± 0 | 7 |
| `composition_to_lifetime_scale` | 1 | ± 0 | 6 |
| `core_temp_to_cno_fraction` | 8 | ± 0 | 20 |
| `luminosity_class_to_abs_magnitude` | 0 | ± 0 | 3 |
| `luminosity_from_radius_temp` | 1 | ± 0 | 163 |
| `absolute_bolometric_magnitude` | 6 | ± 0 | 99 |
| `distance_modulus` | 11 | ± 1 | 97 |
| `bolometric_correction` | 12 | ± 1 | 129 |
| `bolometric_correction_cool` | 14 | ± 1 | 122 |
| `bolometric_correction_hot` | 14 | ± 1 | 133 |
| `effective_temperature` | 18 | ± 1 | 171 |
| `log_surface_gravity` | 12 | ± 1 | 101 |
| `grey_atmosphere_temperature` | 15 | ± 1 | 331 |
| `kramers_opacity` | 14 | ± 0 | 169 |
| `mass_luminosity` | 10 | ± 1 | 159 |
| `main_sequence_lifetime` | 11 | ± 0 | 169 |
| `evolutionary_phase` | 15 | ± 1 | 184 |
| `planck_radiance_nm` | 10 | ± 0 | 248 |
| `doppler_shift` | 1 | ± 0 | 6 |
| `gaussian_profile` | 8 | ± 3 | 71 |
| `pseudo_voigt_profile` | 45 | ± 5 | 1,502 |
| `pp_chain_rate` | 2 | ± 0 | 169 |
| `cno_cycle_rate` | 17 | ± 1 | 166 |
| `triple_alpha_rate` | 9 | ± 3 | 387 |
| `sse_zams_luminosity` | 58 | ± 12 | 1,865 |
| `sse_zams_radius` | 101 | ± 10 | 2,057 |
| `sse_zams_properties` | 220 | ± 43 | 4,440 |
| `sse_t_bgb` | 67 | ± 20 | 425 |
| `sse_ms_lifetime` | 88 | ± 23 | 1,377 |
| `sse_tms_luminosity` | 71 | ± 25 | 1,264 |
| `sse_tms_radius` | 206 | ± 68 | 3,011 |
| `sse_ms_properties` | 901 | ± 163 | 13,849 |
| `sse_lbgb` | 109 | ± 5 | 1,555 |
| `sse_hg_luminosity` | 3,710 | ± 160 | — |
| `sse_hg_radius` | 3,989 | ± 154 | — |
| `sse_rgb_luminosity` | 3,757 | ± 221 | — |
| `sse_rgb_radius` | 183 | ± 15 | 2,347 |
| `sse_evolve` | 19,456 | ± 912 | — |
| `sse_evolve_core_he_burning` | 1,277,896 | ± 65,239 | — |
| `sse_evolve_tp_agb` | 1,708,797 | ± 93,799 | — |
| `sse_evolve_white_dwarf` | 1,295,295 | ± 369,150 | — |
| `sse_evolve_helium_star` | 5,233 | ± 1,516 | — |
| `sse_timescales` | 4,214 | ± 653 | — |
| `sse_model_new` | 2,613 | ± 259 | — |
| `sse_evolve_constant_mass_core_he_burning` | 4,952 | ± 325 | — |
| `sse_evolve_constant_mass_white_dwarf` | 3,000 | ± 508 | — |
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
| `_tara_exp` | 70.7 | 65.1 |
| `_tara_expm1` | 72.5 | 66.9 |
| `_tara_ln` | 114.0 | 108.4 |
| `_tara_log10` | 143.0 | 137.4 |
| `_tara_pow` | 198.0 | 192.4 |
| `_tara_powi(x, 5)` | 209.0 | 203.4 |
| `_tara_powi(x, 2)` | 7.3 | 1.6 |
| `_tara_max` | 9.2 | 3.5 |

Recorded 2026-12-18 by `scripts/bench-history.sh` on x86_64 ELF, at a load average of 14.72 on 16 threads from another
session's work, so read them as upper values. P5 timed the same functions, also under load, at 46 (`exp`), 57 (`ln`), 82
(`log10`) and 151 (`pow`) ns ([port-parity.md](development/port-parity.md)).

## Cyrius only: JSON

`tests/json.bcyr`. 1.1.0 benched no serde, so there is no Rust figure to set these against.

| Operation | ns a call, least of 15 windows |
|---|---:|
| write an f64 of about 17 digits | 1,442 |
| read a document that is one f64 of 16 digits | 315 |
| write an error with a 46-byte message | 313 |
| read it back | 663 |

Recorded 2026-12-18 at a load average of 20.54 on 16 threads from another session's work, so read them as upper values. The
f64's cost is bayan's shortest-digits printer; a document's cost is mostly its numbers.
