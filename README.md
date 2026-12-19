# Tara

**Tara** (Sanskrit: तारा — star) — stellar astrophysics engine for the AGNOS science stack.

## What it does

Core library for star classification, stellar evolution, nucleosynthesis, spectral analysis, and atmosphere modeling. Provides cross-crate bridges to other AGNOS crates (falak, prakash, tanmatra) and visualization data structures for soorat rendering.

## Status

**2.0.0 is the port of the Rust crate 1.1.0 to Cyrius.** It has every public item,
test, benchmark and example of 1.1.0, and every transcendental is correctly rounded, so results are the same on every target.

1.1.0 is the final Rust release. It stays on crates.io and receives no new features.

## Use it

```toml
[deps.tara]
git = "https://github.com/MacCracken/tara.git"
tag = "2.0.1"
modules = ["dist/tara.cyr"]
```

```cyrius
var sun: TaraStellarState;
tara_sse_evolve(&sun, 1.0, TARA_Z_SUN, 4600000000.0);        # 1 solar mass, solar metals, today: 5,753 K
```

- [Getting started](docs/guides/getting-started.md), and five runnable [examples](docs/examples/)
- [Migrating from 1.x](docs/guides/migration-2.0.md), with what each part of the Rust crate became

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
| `soorat` | Visualization structs, colours and SSE evolution tracks for soorat rendering |

## Features

Everything is in one bundle, and a program carries only what it calls. Log events are compiled in with `-D TARA_LOGGING`, through
the stdlib's sakshi, at the level `TARA_LOG` asks for.

[Bridges](docs/guides/bridges.md) are bundles of their own: `dist/tara-optics.cyr` joins tara to prakash, for a star's colour and brightness to the
eye; `dist/tara-thermal.cyr` to ushma, for the ions and excited atoms of its atmosphere; and `dist/tara-nuclear.cyr` to kimiya, for
hydrogen's lines, the weight of a gas, the energy of a burning and a supernova's nickel.

## Consumers

AGNOS science stack, kiran, joshua, simulation apps.

## Development

See [CLAUDE.md](CLAUDE.md) for development process, conventions, and work loop.
See [CONTRIBUTING.md](CONTRIBUTING.md) for contribution guidelines.

```sh
cyrius deps                                     # resolve dependencies (vendors lib/)
python3 -I -B scripts/oracle/gen.py --write .   # write the golden corpus the tests replay
cyrius test                                     # run the suites
bash scripts/gates.sh                           # every gate, on three targets: what CI runs
```

## Citation

The `sse` module implements the single-star evolution formulae of Hurley, Pols & Tout (2000), with the zero-age main
sequence fits of Tout et al. (1996). Cite them when you use its results.

## License

GPL-3.0-only
