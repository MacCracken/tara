# Benchmarks: Rust 1.1.0 against the Cyrius port

The Rust column is tara 1.1.0's own record: 57 criterion benches, recorded 2026-12-11T23:08:14Z and copied as text from
`rust-old/bench-history.csv`. No Rust is built or run for this file (ADR 001). Each Cyrius twin lands with its module
(port plan §9). Speed is measured, never gated; a claim of a speedup carries its numbers here and in the CHANGELOG.

**The Rust column is indicative.** The host varied by up to about 1.7× between runs that day (CHANGELOG 1.1.0,
Performance).

**Method for the twins**: the minimum of three runs on one pinned core, with nothing else running, read against a floor
(the same loop with no call).

Figures are ns per call. All 57 of 1.1.0's benches have their twins (`tests/physics.bcyr` and `tests/sse.bcyr`). Each is the least of
three runs on one core, less the 2.7 and 2.8 ns of a call that only reads its argument. They were recorded on 2026-12-18 and are 2.0.1's,
whose integer powers are faster than 2.0.0's, at a load average of 2 to 3 on 16 threads from another session's work. Most of each is
its correctly rounded primitives, as the plan's §9 expects: one `log10` or `pow` is about 80 to 140 ns here.
- 42 of them take 4 to 23 times 1.1.0's time, and none more. The other fifteen take less than 4 times, or a nanosecond or two in both.
- `star_new` and `star_builder` call no primitive: theirs is validation, and records passed through memory.
- The seven marked † follow a star with winds, and are 2.1.1's, which makes them 3 to 6 times faster ([below](#faster-winds-211)). They
  were recorded at a load average of 30 to 38, which slows the other benches by about a quarter, so they are no less than they should be.
- cyrius 6.7.21 built all of these. 6.7.24, 2.2.0's toolchain, takes about a third less time for those with a primitive in them ([below](#cyrius-6724-220)).
- The other SSE twins take 5 to 12 times 1.1.0's time. `sse_model_new` makes the 92 coefficients of a metallicity in 16 µs, and so does
  each function that takes a `z` and needs the giant branch: keep a `TaraSseModel` for many stars of one metallicity.
- A star followed with winds to its late phases takes 2.1 to 4.3 ms, 1.7 to 3.3 times 1.1.0's; in 2.1.0 it took 7.4 to 11.4. A track of 40
  ages costs about what its last age does.

| Bench | Rust 1.1.0 | spread | Cyrius |
|---|---:|---:|---:|
| `star_new` | 34 | ± 6 | 69 |
| `star_builder` | 35 | ± 3 | 72 |
| `stellar_mass_to_mu` | 1 | ± 0 | 1 |
| `temperature_to_peak_wavelength` | 1 | ± 0 | 2 |
| `surface_gravity_to_limb_darkening` | 1 | ± 0 | 6 |
| `composition_to_lifetime_scale` | 1 | ± 0 | 5 |
| `core_temp_to_cno_fraction` | 8 | ± 0 | 17 |
| `luminosity_class_to_abs_magnitude` | 0 | ± 0 | 2 |
| `luminosity_from_radius_temp` | 1 | ± 0 | 15 |
| `absolute_bolometric_magnitude` | 6 | ± 0 | 86 |
| `distance_modulus` | 11 | ± 1 | 84 |
| `bolometric_correction` | 12 | ± 1 | 111 |
| `bolometric_correction_cool` | 14 | ± 1 | 105 |
| `bolometric_correction_hot` | 14 | ± 1 | 115 |
| `effective_temperature` | 18 | ± 1 | 142 |
| `log_surface_gravity` | 12 | ± 1 | 87 |
| `grey_atmosphere_temperature` | 15 | ± 1 | 147 |
| `kramers_opacity` | 14 | ± 0 | 141 |
| `mass_luminosity` | 10 | ± 1 | 137 |
| `main_sequence_lifetime` | 11 | ± 0 | 145 |
| `evolutionary_phase` | 15 | ± 1 | 156 |
| `planck_radiance_nm` | 10 | ± 0 | 80 |
| `doppler_shift` | 1 | ± 0 | 6 |
| `gaussian_profile` | 8 | ± 3 | 61 |
| `pseudo_voigt_profile` | 45 | ± 5 | 401 |
| `pp_chain_rate` | 2 | ± 0 | 24 |
| `cno_cycle_rate` | 17 | ± 1 | 143 |
| `triple_alpha_rate` | 9 | ± 3 | 207 |
| `sse_zams_luminosity` | 58 | ± 12 | 560 |
| `sse_zams_radius` | 101 | ± 10 | 977 |
| `sse_zams_properties` | 220 | ± 43 | 1,685 |
| `sse_t_bgb` | 67 | ± 20 | 305 |
| `sse_ms_lifetime` | 88 | ± 23 | 759 |
| `sse_tms_luminosity` | 71 | ± 25 | 499 |
| `sse_tms_radius` | 206 | ± 68 | 1,663 |
| `sse_ms_properties` | 901 | ± 163 | 6,668 |
| `sse_lbgb` | 109 | ± 5 | 852 |
| `sse_hg_luminosity` | 3,710 | ± 160 | 23,126 |
| `sse_hg_radius` | 3,989 | ± 154 | 25,367 |
| `sse_rgb_luminosity` | 3,757 | ± 221 | 23,097 |
| `sse_rgb_radius` | 183 | ± 15 | 1,367 |
| `sse_evolve` | 19,456 | ± 912 | 46,179 † |
| `sse_evolve_core_he_burning` | 1,277,896 | ± 65,239 | 2,129,997 † |
| `sse_evolve_tp_agb` | 1,708,797 | ± 93,799 | 2,919,997 † |
| `sse_evolve_white_dwarf` | 1,295,295 | ± 369,150 | 4,255,997 † |
| `sse_evolve_helium_star` | 5,233 | ± 1,516 | 28,976 |
| `sse_timescales` | 4,214 | ± 653 | 24,829 |
| `sse_model_new` | 2,613 | ± 259 | 15,828 |
| `sse_evolve_constant_mass_core_he_burning` | 4,952 | ± 325 | 30,839 |
| `sse_evolve_constant_mass_white_dwarf` | 3,000 | ± 508 | 25,907 |
| `sse_model_evolve_track_40_ages` | 1,561,634 | ± 131,117 | 3,918,997 † |
| `sse_model_evolve_ms` | 10,648 | ± 946 | 31,309 † |
| `sse_model_evolve_core_he_burning` | 845,759 | ± 110,712 | 2,092,997 † |
| `soorat_temperature_to_bv` | 6 | ± 0 | 22 |
| `soorat_temperature_to_bv_hot` | 6 | ± 0 | 22 |
| `soorat_temperature_to_rgb` | 16 | ± 0 | 161 |
| `soorat_star_viz_from_star` | 44 | ± 5 | 321 |

## Faster winds (2.1.1)

2.1.0 and 2.1.1 run in turn on one core, five times each, with the load average at 30 from another session's work: ns a call, the least of all
windows. The ratio is what to read; a function that did not change reads 0.81 to 1.25 here.

| Bench | 2.1.0 | 2.1.1 | faster |
|---|---:|---:|---:|
| `sse_evolve`, the Sun today | 173,721 | 56,621 | 3.1 × |
| `sse_model_evolve_ms`, the same with a model at hand | 188,388 | 31,314 | 6.0 × |
| `sse_evolve_core_he_burning` | 9,742,000 | 2,660,000 | 3.7 × |
| `sse_model_evolve_core_he_burning` | 11,287,000 | 2,093,000 | 5.4 × |
| `sse_evolve_tp_agb` | 12,954,000 | 2,920,000 | 4.4 × |
| `sse_evolve_white_dwarf` | 16,474,000 | 4,310,000 | 3.8 × |
| `sse_model_evolve_track_40_ages` | 17,581,000 | 3,919,000 | 4.5 × |

What a load cannot distort is how often a run calls a primitive:

| Star, with winds | steps | `pow`, 2.1.0 | `pow`, 2.1.1 | all others, 2.1.0 | all others, 2.1.1 |
|---|---:|---:|---:|---:|---:|
| the Sun today | 10 | 533 | 83 | 570 | 137 |
| the Sun to a white dwarf | 929 | 68,482 | 15,564 | 27,408 | 7,043 |
| 5 solar masses to a white dwarf | 610 | 54,646 | 12,117 | 17,249 | 8,037 |
| 20 solar masses to a neutron star | 194 | 29,709 | 8,396 | 9,445 | 5,925 |
| 60 solar masses to a black hole | 210 | 31,332 | 15,225 | 11,191 | 9,485 |

## cyrius 6.7.24 (2.2.0)

2.1.2 as cyrius 6.7.21 builds it, and 2.2.0 as 6.7.24 does, run in turn on one core: the least of eight runs of each. The code is the same but for
the optics bridge's copy of its table. The load average was 50 to 65 on 16 threads, which makes these figures up to twice those of the other tables, so
only the ratio of the two says something.

| Bench | 2.1.2 | 2.2.0 | |
|---|---:|---:|---:|
| `sse_evolve_white_dwarf` | 5,556,000 | 3,805,000 | −32 % |
| `sse_model_evolve_track_40_ages` | 5,506,000 | 3,655,000 | −34 % |
| `sse_model_evolve_ms` | 43,815 | 29,536 | −33 % |
| `sse_model_new` | 29,057 | 19,766 | −32 % |
| `sse_zams_radius` | 1,763 | 1,128 | −36 % |
| `triple_alpha_rate` | 399 | 246 | −38 % |
| `absolute_bolometric_magnitude` | 154 | 103 | −33 % |
| `planck_radiance_nm` | 151 | 116 | −23 % |
| `optics_blackbody_srgb` | 13,942 | 9,852 | −29 % |
| `thermal_saha_ratio` | 456 | 313 | −31 % |
| `nuclear_nickel_decay` | 531 | 350 | −34 % |
| `mathx_pow` | 258 | 160 | −38 % |
| `mathx_exp` | 91 | 66 | −27 % |

All 25 benches of SSE take 27 to 47 % less. What calls no primitive, such as `star_new`, `luminosity_class_to_abs_magnitude` or reading and writing
JSON, takes about what it did.

## Cyrius only: the primitives

`tests/mathx.bcyr`. criterion has no twin for these, because 1.1.0 called glibc. They are the floor under every formula that
calls them.

| Primitive | ns a call, least of 15 windows | less the loop's floor |
|---|---:|---:|
| `_tara_exp` | 47.9 | 43.0 |
| `_tara_expm1` | 55.2 | 50.3 |
| `_tara_ln` | 60.4 | 55.5 |
| `_tara_log10` | 80.8 | 75.9 |
| `_tara_pow` | 138.0 | 133.1 |
| `_tara_powi(x, 5)` | 14.9 | 10.0 |
| `_tara_powi(x, 2)` | 6.1 | 1.2 |
| `_tara_max` | 7.4 | 2.5 |

Recorded 2026-12-18 by `scripts/bench-history.sh` on x86_64 ELF, at a load average of 2 to 5 on 16 threads from another session's work. P5 timed the same functions, also under load, at 46 (`exp`), 57 (`ln`), 82
(`log10`) and 151 (`pow`) ns ([port-parity.md](development/port-parity.md)).

## Cyrius only: the bridges

`tests/optics.bcyr`, `tests/thermal.bcyr` and `tests/nuclear.bcyr`. A call of the optics bridge adds up the Planck function at 81 wavelengths, about 90 ns
each. One of the thermal bridge is one or two exponentials and, where there are ions, a power. Of the nuclear bridge, a series is 30 lines, each rounded once
from its exact quotient, and nickel's decay four exponentials.

| Operation | ns a call, least of three runs |
|---|---:|
| `tara_optics_blackbody_xyz` | 7,340 |
| `tara_optics_blackbody_srgb` | 7,863 |
| `tara_optics_luminous_efficacy` | 7,382 |
| `tara_optics_illuminance` | 7,354 |
| `tara_thermal_saha_ratio` | 265 |
| `tara_thermal_hydrogen_ionization` | 274 |
| `tara_thermal_hydrogen_excitation` | 83 |
| `tara_thermal_balmer_strength` | 358 |
| `tara_nuclear_hydrogen_lines` | 2,334 |
| `tara_nuclear_mean_molecular_weight`, three elements | 52 |
| `tara_nuclear_process_energy_mev` | 28 |
| `tara_nuclear_nickel_decay` | 275 |

Recorded 2026-12-18 at a load average of 4 on 16 threads from another session's work, and the nuclear bridge's at 6 to 9.

## Cyrius only: JSON

`tests/json.bcyr`. 1.1.0 benched no serde, so there is no Rust figure to set these against.

| Operation | ns a call, least of 15 windows |
|---|---:|
| write an f64 of about 17 digits | 1,129 |
| read a document that is one f64 of 16 digits | 267 |
| write an error with a 46-byte message | 268 |
| read it back | 554 |

Recorded 2026-12-18 at a load average of 2 to 5 on 16 threads from another session's work. The
f64's cost is bayan's shortest-digits printer; a document's cost is mostly its numbers.
