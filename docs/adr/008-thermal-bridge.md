# 008 — The thermal bridge: hydrogen in a star's atmosphere

**Status**: Accepted (the maintainer, 2026-12-18: "Accept all")
**Date**: 2026-12-18

## Context

tara gives a spectral class from a temperature but not the reason for it: why hydrogen's lines are strongest in class A and weak in
hotter and cooler stars. The reason is in two laws, Boltzmann's for the levels and Saha's for the ions, and ushma has what both are made
of (`us_boltzmann_ratio`, `us_partition_translational`).

## Decision

`src/thermal.cyr`, on ushma 2.0.1. `p_e` is the electron pressure in Pa.

| Function | Gives |
|---|---|
| `tara_thermal_saha_ratio(temperature_k, p_e, ionization_ev, lower, upper)` | ions over atoms for any element, from its partition functions |
| `tara_thermal_hydrogen_ionization(temperature_k, p_e)` | the ionised share of hydrogen |
| `tara_thermal_hydrogen_excitation(temperature_k)` | the share of neutral hydrogen in its second level |
| `tara_thermal_balmer_strength(temperature_k, p_e)` | the share of all hydrogen that can absorb the Balmer lines |

The probe put the strongest Balmer absorption at 9,870 K for 20 Pa, where Carroll & Ostlie's textbook has about 9,900 K. Hydrogen's
neutral partition function is taken as 2, which holds while few atoms are excited.

Hydrogen's two energies are tara's, from NIST: 13.598434599702 eV to ionise it, and 10.19882993 eV to its second level, the mean of that
level's three parts by their weights.

## Alternatives considered

- **`us_radiation`**: a star's luminosity, which tara has.
- **ushma's heat equation for cooling white dwarfs.** It needs a conductivity and a heat capacity that neither library has for such
  matter, and SSE has its own cooling law.
