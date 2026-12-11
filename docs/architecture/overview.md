# Tara Architecture

## Module Map

```
tara (lib)
├── star            Core Star type, SpectralClass enum (OBAFGKM + WLTY), StarBuilder
├── constants       Physical and astronomical constants (IAU 2015, CODATA 2022)
├── classification  HR diagram positioning, spectral classification, luminosity classes
├── evolution       Mass-luminosity relation, MS lifetime, evolutionary phases, remnants
├── sse             SSE single-star evolution (Tout et al. 1996, Hurley et al. 2000)
│   ├── (sse.rs)    ZAMS/TMS anchors, MS L(τ), R(τ) with hook; public API:
│   │               evolve / evolve_with / evolve_helium_star / timescales,
│   │               SseModel::evolve_track,
│   │               SseModel, StellarType (kw 0–15), SseOptions
│   ├── tables      xg / xh coefficient tables from Hurley's zdata.h
│   ├── giant       zcnsts GB part (gbp, zpars) + GB/CHeB/AGB/naked-He zfuncs
│   ├── track       star.f: timescales, characteristic L, GB parameters
│   ├── hrdiag      hrdiag.f as a stateless evaluator at constant mass
│   └── evolv       evolv1.f / mlwind.f / deltat.f: time-stepped evolution with winds
├── spectral        Planck radiance, Doppler shifts, line profiles (Gaussian/Lorentzian/Voigt)
├── nucleosynthesis pp-chain, CNO cycle, triple-alpha rates and branch fractions
├── atmosphere      T_eff, log(g), grey atmosphere, opacity, limb darkening
├── luminosity      Stefan-Boltzmann, magnitudes, distance modulus, bolometric correction
├── bridge          Cross-crate conversions
│   ├── falak       Mass → μ, luminosity class → abs magnitude
│   ├── prakash     Temperature → peak wavelength, gravity → limb darkening
│   └── tanmatra    Composition → lifetime, core temp → CNO fraction
├── integration/
│   └── soorat      Visualization structs and SSE evolution tracks (feature: soorat-compat)
├── logging         Tracing init with try_init() and try_init_dev() (feature: logging)
└── error           TaraError, Result alias
```

## Data Flow

1. Consumers construct `Star` with physical properties or use `sse::evolve()` for age-dependent evolution
2. SSE module provides metallicity-dependent stellar evolution from ZAMS through remnant formation
3. Bridge functions convert between tara values and other AGNOS crate primitives
4. Soorat integration structs package stellar data for visualization rendering

## Consumers

- **AGNOS science stack** — primary consumer, uses tara as the stellar astrophysics vocabulary
- **kiran** — stellar simulation
- **joshua** — science pipeline
- **Simulation apps** — downstream applications consuming tara types

## Design Decisions

- Flat library crate — no nested sub-crates
- Feature-gated optional dependencies — consumers pull only what they need
- All public types are `Serialize + Deserialize` for data interchange
- `#[non_exhaustive]` on all public enums and structs for forward compatibility
- Zero `unwrap`/`panic` in library code — all fallible operations return `Result`
- SSE coefficients and formulae ported from Hurley's SSE Fortran (zcnsts.f, zfuncs.f, star.f, hrdiag.f; as shipped with AMUSE and COSMIC). Fortran 1-based array numbering is kept in `giant`/`track`/`hrdiag` so the code can be checked line by line
- `sse::evolve` integrates SSE with its winds using SSE's own time-step control (a literal port of `evolv1`, including its by-reference trial `hrdiag` calls). With winds off (η = 0) a stateless analytic evaluator is used instead: phase events are located analytically rather than by time-stepping. Like COSMIC, masses above 100 M☉ are not capped
- `#[must_use]` on all pure functions
- `#![forbid(unsafe_code)]`
