# Tara

**Tara** (Sanskrit: तारा — star) — stellar astrophysics engine for the AGNOS science stack.

## What it does

Core library for star classification, stellar evolution, nucleosynthesis, spectral analysis, and atmosphere modeling. Provides cross-crate bridges to other AGNOS crates (falak, prakash, tanmatra) and visualization data structures for soorat rendering.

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

```toml
[dependencies]
tara = { version = "1.1.0", features = ["soorat-compat"] }
```

## Status

1.1.0 is the final Rust release: Tara is being ported to Cyrius. The crate
remains available; new work happens in the port (see
[the roadmap](docs/development/roadmap.md)).

## Consumers

AGNOS science stack, kiran, joshua, simulation apps.

## Development

See [CLAUDE.md](CLAUDE.md) for development process, conventions, and work loop.
See [CONTRIBUTING.md](CONTRIBUTING.md) for contribution guidelines.

```sh
make check    # fmt + clippy + test + audit
make bench    # run benchmarks
make doc      # build documentation
```

## License

GPL-3.0-only
