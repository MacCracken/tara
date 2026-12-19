# Tara

**Tara** (Sanskrit: तारा — star) — stellar astrophysics engine for the AGNOS science stack.

## What it does

Core library for star classification, stellar evolution, nucleosynthesis, spectral analysis, and atmosphere modeling. Provides cross-crate bridges to other AGNOS crates (falak, prakash, tanmatra) and visualization data structures for soorat rendering.

## Status

**Tara is being ported from Rust to Cyrius. The port has everything but the visualization
structs: the closed-form physics, and SSE's evolution of single stars with and without winds.** It ships as 2.0.0. Progress is in
[`state.md`](docs/development/state.md), and the [port plan](docs/development/tara-port-plan.md) says what comes when.

Until then, use the Rust crate. 1.1.0 is the final Rust release; it stays on crates.io and receives no new features.

```toml
[dependencies]
tara = { version = "1.1.0", features = ["soorat-compat"] }
```

The modules and features below are 1.1.0's, which is the port's functional spec.

## Modules

| Module | Purpose |
|--------|---------|
| `star` | Core `Star` type and Morgan-Keenan spectral classes (OBAFGKM + WLTY) |
| `constants` | Physical and astronomical constants (IAU 2015, CODATA 2022) |
| `classification` | Hertzsprung-Russell diagram positioning and taxonomy |
| `evolution` | Main sequence, red giant, white dwarf, supernova tracks |
| `sse` | Hurley SSE single-star evolution, ZAMS to remnant, with SSE stellar winds (Tout et al. 1996, Hurley et al. 2000) |
| `spectral` | Absorption, emission, Doppler shift, line broadening |
| `nucleosynthesis` | Fusion chains, element production, energy release |
| `atmosphere` | Opacity, radiative transfer, limb darkening |
| `luminosity` | Magnitude and distance calculations |
| `bridge` | Cross-crate primitive-value conversions (falak, prakash, tanmatra) |
| `integration::soorat` | Visualization structs and SSE evolution tracks for soorat rendering (feature-gated) |

## Features

| Feature | What it enables |
|---------|----------------|
| `soorat-compat` | Soorat visualization integration |
| `logging` | Tracing-based logging via `tracing-subscriber` |
| `optics` | Reserved for a future prakash bridge (no-op today) |
| `thermal` | Reserved for a future ushma bridge (no-op today) |
| `nuclear` | Reserved for a future kimiya bridge (no-op today) |

In 2.0.0, `soorat-compat` is part of the one core bundle, `logging` becomes the build flag `-D TARA_LOGGING`, and the
three reserved names stay reserved until the port is complete.

## Consumers

AGNOS science stack, kiran, joshua, simulation apps.

## Development

See [CLAUDE.md](CLAUDE.md) for development process, conventions, and work loop.
See [CONTRIBUTING.md](CONTRIBUTING.md) for contribution guidelines.

```sh
cyrius deps                             # resolve dependencies (vendors lib/)
cyrius build src/main.cyr build/tara    # compile
cyrius test                             # run the suites
cyrius audit                            # fmt, lint, docs, tests, bench
```

## Citation

The `sse` module implements the single-star evolution formulae of Hurley, Pols & Tout (2000), with the zero-age main
sequence fits of Tout et al. (1996). Cite them when you use its results.

## License

GPL-3.0-only
