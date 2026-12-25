# 009 — The nuclear bridge: lines, weights, energies and nickel

**Status**: Accepted (the maintainer, 2026-12-18: "Accept all")
**Date**: 2026-12-18

## Context

Two of tara's functions ask for numbers that the caller must look up: `tara_spectral_profile_from_star_blackbody` takes absorption lines,
and `tara_scale_height` a mean molecular weight. kimiya has the atomic data for both. Its reaction energies and decay chains also reach
what tara leaves open: where a star's energy comes from, and the light of a supernova.

## Decision

`src/nuclear.cyr`, on kimiya 2.0.3.

| Function | Gives |
|---|---|
| `tara_nuclear_hydrogen_lines(out, series, lambda_min_nm, lambda_max_nm)` | a series' lines in a range, ready for a spectral profile |
| `tara_nuclear_mean_molecular_weight(atomic_numbers, mass_fractions, count, ionized)` | the weight of a mixture, neutral or wholly ionised |
| `tara_nuclear_process_energy_mev(process)` | the energy of one hydrogen or helium burning, from the masses |
| `tara_nuclear_nickel_decay(out, nickel_mass_solar, age_days, err)` | what is left of a supernova's nickel-56, its cobalt and iron, and the power |

The probe gave Hα at 656.470 nm, 1.306 and 0.622 for the Sun's mixture (textbooks have 1.30 and 0.62), and 26.731 and 7.275 MeV for the
two burnings (`TARA_PP_CHAIN_ENERGY_MEV` is 26.73). The power is checked against Nadyozhin (1994). kimiya has no helium-4 mass and no
nickel or cobalt, so those few constants are tara's: helium-4's and nickel-56's masses are AME2020's, the half-lives of nickel-56 and cobalt-56
(6.075 and 77.236 days) NUBASE2020's, and the energies of their decays (1.721 and 3.731 MeV) the sums of ENSDF's gamma rays and positrons.

kimiya's data was compared with its sources first ([port-parity.md](../development/port-parity.md)). Two atomic weights were wrong, helium's
and beryllium's, and kimiya 2.0.3 corrected them before this shipped.

## Alternatives considered

- **`semi_empirical_binding_energy`.** It is a fit, and poor for helium, where measured masses exist.
- **Reaction rates on kimiya's kinetics.** Those are chemical; Gamow rates are a 2.2 item of tara's own (2.5.x of the [roadmap](../development/roadmap.md) since 2026-12-24).

## Since 2.2.0 (2026-12-24)

kimiya 2.1.0 has all the digits that the CIAAW publishes for the 70 elements whose standard atomic weight is one value. 2.0.3 had 35 of them rounded
further, and those change, by at most 21.2 parts per million (fluorine). The 14 whose standard weight is an interval, hydrogen, carbon, nitrogen and oxygen among
them, keep the value they had. `tara_nuclear_mean_molecular_weight` follows: 187 of its 414 golden rows change, none by more. The Sun's neutral mixture changes by 5 in
100 million. They were compared with the published table again ([port-parity.md](../development/port-parity.md)). Nothing else of the bridge uses them.
