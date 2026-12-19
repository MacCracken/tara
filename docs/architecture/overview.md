# Tara Architecture

tara is a Cyrius library since 2.0.0. This page gives its modules, then the map of the Rust 1.1.0 crate they were ported
from.

## Module map

One core bundle, `dist/tara.cyr`. The order is the dependency order in `cyrius.cyml` `[lib]`, and no `src/` file includes
another.

| Module | Ported in | Content |
|---|---|---|
| `mathx` | M1 | correctly rounded `exp`, `expm1`, `ln`, `log10`, `pow`, `powi`; Rust's NaN rules (ADR 003) |
| `constants` | M1 | generated from the spec record |
| `error`, `logging`, `json`, `owned` | M1 | `TARA_ERR_*` and `TaraError`; events under `-D TARA_LOGGING`; the JSON layer (ADR 004); owned arrays |
| `star`, `classification`, `luminosity`, `atmosphere`, `spectral`, `nucleosynthesis`, `evolution`, `bridge` | M2 | one per Rust module |
| `sse_data`, `sse_ms` | M3 | the generated coefficient tables; ZAMS, TMS and main-sequence fits |
| `sse_giant`, `sse_track` | M4 | `zcnsts` / `zfuncs`; `star.f`'s timescales |
| `sse_types`, `sse_hrdiag`, `sse` | M5 | the types, options and their JSON; `hrdiag` at constant mass; the public API |
| `sse_evolv`, `sse_model` | M6 | `evolv1`, `mlwind`, `deltat`; `TaraSseModel` and `evolve_track` |
| `soorat` | M7 | visualization structs |

Each bridge is a file and a bundle of its own, which a program lists after the core ([ADR 006](../adr/006-how-bridges-are-built.md)):

| Module | Bundle | Stands on | Content |
|---|---|---|---|
| `optics` | `dist/tara-optics.cyr` | prakash | a star's colour by the CIE 1931 observer, its luminous efficacy and illuminance |
| `thermal` | `dist/tara-thermal.cyr` | ushma, with hisab | Saha's and Boltzmann's laws: hydrogen's ionised and excited shares, and the Balmer lines' strength |
| `nuclear` | `dist/tara-nuclear.cyr` | kimiya, with hisab | hydrogen's lines, mean molecular weights, the energies of the burnings, and the decay of nickel-56 |

## The functional spec: Rust 1.1.0 (`rust-old/src/`)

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

1. Consumers make a `TaraStar` with physical properties, or use `tara_sse_evolve` for a star's state at an age
2. SSE module provides metallicity-dependent stellar evolution from ZAMS through remnant formation
3. Bridge functions convert between tara values and other AGNOS crate primitives
4. Soorat integration structs package stellar data for visualization rendering

## Consumers

- **AGNOS science stack** — primary consumer, uses tara as the stellar astrophysics vocabulary
- **kiran** — stellar simulation
- **joshua** — science pipeline
- **Simulation apps** — downstream applications consuming tara types

## Design decisions

Decisions and their reasons are in [`../adr/`](../adr/). What the port keeps from 1.1.0's design:

- A flat library; consumers pay only for what they call (dead code is eliminated)
- Every public type has a JSON form (1.x's, byte for byte), and enums are append-only
- No abort path in library code: every fallible operation returns an error
- SSE keeps the Fortran's 1-based array numbering, so it can be checked line by line against `zcnsts.f`, `zfuncs.f`,
  `star.f`, `hrdiag.f` and `evolv1.f`
- `evolve` integrates SSE with its winds using SSE's own time-step control, including its by-reference trial `hrdiag`
  calls. The run keeps what its steps share, in itself and never in the model. With winds off (η = 0) a stateless analytic evaluator is used instead. Like COSMIC, masses above 100 M☉ are not
  capped
