# Tara Roadmap

> **1.1.0 is the final Rust release.** Tara is being ported to Cyrius; the
> Rust crate stays available but receives no new features. Everything under
> "Carried to the Cyrius port" is the port's backlog, not planned Rust work.
> The port's plan of record (decisions accepted 2026-12-18; M0 not begun) is
> [`tara-port-plan.md`](tara-port-plan.md).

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

## Carried to the Cyrius port

### From the 1.0.1 audit

- The reserved `optics` / `thermal` / `nuclear` features get real prakash /
  ushma / kimiya bridges (decided 2026-12-18, port plan D5): reserved in 2.0.0,
  and built only after the port is complete, as the first 2.1 work
- Consider switching `pp_chain_rate` / `cno_cycle_rate` from local power laws to
  the full non-resonant (Gamow) rate forms with screening, valid across 5–50 MK

### SSE follow-ups

- Convective envelope mass, radius and gyration radius (SSE `mrenv`), and
  stellar spin / magnetic braking (SSE `evolv1` spin terms)
- Modern wind prescriptions beyond SSE's own (below)
- Faster wind integration: most of the ~1.4 µs per step is `star()`
  recomputed as the current mass changes; splitting it into its
  initial-mass and current-mass parts would cut late-phase `evolve` calls
  (~1 ms) substantially

### Stellar Winds & Mass Loss

SSE's own winds shipped in 1.1.0 (Reimers, Vassiliadis & Wood 1993,
Nieuwenhuijzen & de Jager 1990, WR-like, helium-star and LBV terms).
Remaining, as alternatives to them:

- Bloecker (1995) AGB mass loss
- Vink et al. (2001) OB star line-driven winds
- Nugis & Lamers (2000) Wolf-Rayet winds
- de Jager et al. (1988) general fallback prescription

### Remnant Formation

- Fryer et al. (2012) rapid/delayed core-collapse remnant mass prescriptions
- Pair-instability and pulsational pair-instability supernova mass gaps
- Cummings et al. (2018) updated WD initial-final mass relation
- Metallicity-dependent remnant type boundaries

## Port backlog — Binary Evolution & Population Tools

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

## Port backlog — Observational Interface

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
