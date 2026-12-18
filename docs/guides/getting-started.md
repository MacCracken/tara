# Getting started with tara

Tara is mid-port from Rust to Cyrius. Until modules land there is no library to call: this guide covers building the
tree and adding a module to it.

## Build

```sh
cyrius deps                              # resolve dependencies (vendors lib/)
cyrius build src/main.cyr build/tara     # compile
cyrius test                              # run tests/*.tcyr
```

## Layout

- `src/main.cyr` — the scaffold binary; it links no library module.
- `src/<module>.cyr` — library modules, listed in dependency order in `cyrius.cyml` `[lib]`. No `src/` file includes
  another.
- `tests/` — suites (`.tcyr`), benchmarks (`.bcyr`) and fuzz harnesses (`.fcyr`).
- `rust-old/` — the frozen Rust 1.1.0 crate: the functional spec, read as text. It says what to port. It is not the
  oracle: correct values come from the accurate model (ADR 001).

## Adding a module

1. Transcribe its Python model from the Rust text, before any Cyrius.
2. Write `src/<module>.cyr` and append it to `[lib]`.
3. Port its Rust tests and benches, and add its golden rows and JSON round trips.
4. Record every difference from 1.1.0 in [ADR 002](../adr/002-port-api-divergences.md).
5. Run the cleanliness check in [CLAUDE.md](../../CLAUDE.md), then update `state.md` and the CHANGELOG.
