# Tara Roadmap

> **2.0.0 is the port to Cyrius** ([`state.md`](state.md)). 1.1.0 is the final Rust release; it stays on crates.io and
> receives no new features. The port's plan of record is [`tara-port-plan.md`](tara-port-plan.md). None of the plans below
> was folded into the port (D14): each model change lands with its own ADR, golden rows and benchmark numbers.

## Completed

- **1.0.0** (2026-03-31) — core types, classification, evolution, spectral,
  nucleosynthesis, atmosphere, luminosity, SSE MS/HG/RGB fits, soorat integration
- **1.0.1** — toolchain/dependency refresh (MSRV 1.100, criterion 0.8) and a
  P(-1) audit: bolometric correction, pp/CNO normalisation, SSE MS lifetime,
  B−V inversion and input-validation fixes (see CHANGELOG)
- **1.1.0** — complete SSE single-star evolution with SSE's stellar winds: a
  port of Hurley's `star.f` / `hrdiag.f` / `mlwind.f` / `deltat.f` /
  `evolv1.f` covering the giant branch (`lgbtf`), core
  helium burning (L_HeI, L_ZAHB, R_ZAHB, R_min, blue loops), early and
  thermally pulsing AGB with third dredge-up, naked helium stars (kw 7–9),
  core-mass growth on the GB/AGB, Mc_BGB from `mcheif` / `mcagbf`, SSE white
  dwarf / neutron star / black hole / massless remnants, COSMIC-style R_TMS
  extrapolation above 200 M☉, Reimers / Vassiliadis & Wood /
  Nieuwenhuijzen & de Jager / WR-like / helium-star / LBV winds with MS
  rejuvenation, a constant-mass analytic mode, a reusable `SseModel` and
  `evolve_track` for sampling one integration
- **2.0.0** (2026-12-18) — the port to Cyrius: everything 1.1.0 does, at correctly rounded accuracy, f64 only
- **2.0.1** (2026-12-18) — the post-release audit: faster integer powers, and one refusal that was missing

### 2.0.0's milestones

| Milestone | Content |
|---|---|
| M0 | Scaffold, the oracle (Python model, MPFR, Hurley's Fortran), probes P1–P7 |
| M1 | Foundation: math wrappers, constants, errors, logging, JSON, owned arrays |
| M2 | Closed-form physics: star, classification, luminosity, atmosphere, spectral, nucleosynthesis, evolution, bridge |
| M3 | SSE main sequence |
| M4 | SSE giant branch and timescales |
| M5 | `hrdiag` and constant-mass evolution |
| M6 | The winds integrator |
| M7 | soorat structs |
| M8 | Release: the integration tests, the examples, the migration guide |

## 2.0.x

- The maintainer deletes `rust-old/`, which nothing needs since the audit checked it

## 2.1.0

- The three reserved bridges, each with its own ADR and bundle: `optics` (prakash; built), `thermal` (ushma; built), `nuclear` (kimiya; built)
- kimiya's pin moves to 2.0.3, which corrects helium's and beryllium's atomic weights, once it is released

- When hisab is updated, after the cyrius 6.7 closeout: the pins of ushma, kimiya and hisab move here as they are released, and the gates stop
  letting off hisab's two duplicate names

## 2.1.1

- Faster wind integration, with every golden row the same to the bit: most of 1.1.0's ~1.4 µs per step is `star()` recomputed as the current mass changes. Splitting
  it into its initial-mass and current-mass parts would cut late-phase `evolve` calls substantially. In the port, three in four of the
  55,000 `pow` calls of a 5 M☉ star followed to a white dwarf repeat one of the 256 before them. They are the larger part of its
  11 ms, so keeping them is worth more than any faster `pow`. A cache has to live in the run: a model is shared between threads

## 2.2

- Convective envelope mass, radius and gyration radius (SSE `mrenv`), and stellar spin / magnetic braking (SSE `evolv1`
  spin terms)
- Alternatives to SSE's own winds, as `SseOptions` choices, with SSE's staying the default:
  - Bloecker (1995) AGB mass loss
  - Vink et al. (2001) OB star line-driven winds
  - Nugis & Lamers (2000) Wolf-Rayet winds
  - de Jager et al. (1988) general fallback prescription
- Full non-resonant (Gamow) rate forms with screening for `pp_chain_rate` / `cno_cycle_rate`, valid across 5–50 MK, in
  place of the local power laws

## 2.3 — Remnant formation

- Fryer et al. (2012) rapid/delayed core-collapse remnant mass prescriptions
- Pair-instability and pulsational pair-instability supernova mass gaps
- Cummings et al. (2018) updated WD initial-final mass relation
- Metallicity-dependent remnant type boundaries

## 3.x — Binary evolution and population tools

### Binary Stellar Evolution (BSE)

- Hurley, Tout & Pols (2002) BSE fitting formulae
- Roche lobe overflow (RLOF) and mass transfer stability criteria
- Mass transfer rates (thermal / nuclear / dynamical timescale)
- Orbital evolution under mass loss and mass transfer
- Tidal circularization and synchronization (Zahn 1977)
- Magnetic braking (Rappaport et al. 1983)

### Common Envelope Evolution

- Alpha-lambda formalism (Webbink 1984, de Kool 1990)
- Binding energy parameter λ (tabulated or from structure models)
- Energy-balance with enthalpy option (Ivanova et al. 2013)

### Supernova Natal Kicks

- Maxwellian kick distribution (Hobbs et al. 2005, σ = 265 km/s)
- Reduced kicks for electron-capture supernovae
- Fallback-modulated kicks for black holes (Fryer et al. 2012)

### Population Synthesis Building Blocks

- Initial mass function sampling: Kroupa (2001), Chabrier (2003), Salpeter (1955)
- Isochrone generation from evolutionary tracks
- Interstellar extinction: Cardelli, Clayton & Mathis (1989), Fitzpatrick (1999)

## 3.x — Observational interface

### Compact Object Properties

- White dwarf mass-radius relation (Hamada & Salpeter 1961 / Chandrasekhar theory)
- White dwarf cooling curves (Mestel theory, Fontaine et al. 2001)
- Neutron star mass-radius from TOV equation with selectable EOS
- Black hole Kerr parameter from angular momentum conservation

### Synthetic Photometry

- Filter response curves: Johnson-Cousins UBVRI, 2MASS JHK, SDSS ugriz, Gaia G/BP/RP
- SED convolution with filter response for synthetic magnitudes
- Photometric system conversions

### Chemical Evolution

- AGB yields (Karakas & Lattanzio 2014)
- Massive star yields (Nomoto et al. 2013, Limongi & Chieffi 2018)
- Type Ia yields (Iwamoto et al. 1999)

## Future

- Stellar rotation and rotational mixing (Heger et al. 2000)
- Pre-main-sequence evolution (Hayashi tracks, Kelvin-Helmholtz contraction)
- Pulsation and variability (Cepheid/RR Lyrae instability strip, period-luminosity)
- Gravitational wave progenitor modeling (chirp mass, Peters 1964 inspiral)
- Circumstellar envelopes and AGB dust formation
- Opacity tables: OPAL (Iglesias & Rogers 1996), Ferguson et al. (2005)
- Equation of state: electron degeneracy, Coulomb corrections, NS EOS
