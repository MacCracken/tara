# 009 — The nuclear bridge: lines, weights, energies and nickel

**Status**: Accepted (the maintainer, 2026-12-18: "Accept all")
**Date**: 2026-12-18

## Context

Two of tara's functions ask for numbers that the caller must look up: `tara_spectral_profile_from_star_blackbody` takes absorption lines,
and `tara_scale_height` a mean molecular weight. kimiya has the atomic data for both. Its reaction energies and decay chains also reach
what tara leaves open: where a star's energy comes from, and the light of a supernova.

## Decision

`src/nuclear.cyr`, on kimiya 2.0.2.

| Function | Gives |
|---|---|
| `tara_nuclear_hydrogen_lines(out, series, lambda_min_nm, lambda_max_nm)` | a series' lines in a range, ready for a spectral profile |
| `tara_nuclear_mean_molecular_weight(atomic_numbers, mass_fractions, count, ionized)` | the weight of a mixture, neutral or wholly ionised |
| `tara_nuclear_process_energy_mev(process)` | the energy of one hydrogen or helium burning, from the masses |
| `tara_nuclear_nickel_decay(out, nickel_mass_solar, age_days)` | what is left of a supernova's nickel-56, its cobalt and iron, and the power |

The probe gave Hα at 656.470 nm, 1.306 and 0.622 for the Sun's mixture (textbooks have 1.30 and 0.62), and 26.731 and 7.275 MeV for the
two burnings (`TARA_PP_CHAIN_ENERGY_MEV` is 26.73). The power is checked against Nadyozhin (1994). kimiya has no helium-4 mass and no
nickel or cobalt, so those few constants are tara's, each with its source.

## Alternatives considered

- **`semi_empirical_binding_energy`.** It is a fit, and poor for helium, where measured masses exist.
- **Reaction rates on kimiya's kinetics.** Those are chemical; Gamow rates are a 2.2 item of tara's own.
