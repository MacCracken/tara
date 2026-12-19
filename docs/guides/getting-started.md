# Getting started with tara

## Use it

Add the bundle to your `cyrius.cyml` and call it. The [migration guide](migration-2.0.md#getting-the-library) has the manifest and a first
program, and says what each part of the Rust crate became.

The [examples](../examples/) run as they are from the root of this repository:

```sh
cyrius build docs/examples/star_basics.cyr build/star_basics && ./build/star_basics
```

| Example | Shows |
|---|---|
| `star_basics` | making stars, their classes, lifetimes and remnants, magnitudes, and a star that is refused |
| `spectral_analysis` | a black body's spectrum, Doppler shifts, broadening and line profiles |
| `nucleosynthesis` | the pp chain, the CNO cycle and the triple-alpha process |
| `starlight` | the colours and brightness of five stars, through the [optics bridge](bridges.md) |
| `hydrogen_lines` | why hydrogen's lines are strongest in class A, through the [thermal bridge](bridges.md#thermal) |
| `supernova` | why a supernova fades as it does, through the [nuclear bridge](bridges.md#nuclear) |

Each prints its `.expected` file, which comes from the accurate model, and the gates compare the two on three targets.

## Work on it

```sh
cyrius deps                              # resolve dependencies (vendors lib/)
python3 -I -B scripts/oracle/gen.py --write .   # write the golden corpus the tests replay
cyrius test                              # run tests/*.tcyr
bash scripts/gates.sh                    # every gate, on three targets: what CI runs
```

- `src/<module>.cyr`: the library's modules, in dependency order in `cyrius.cyml` `[lib]`. No `src/` file includes another.
  `src/main.cyr` is a binary that links none of them.
- `tests/`: suites (`.tcyr`), benchmarks (`.bcyr`) and the fuzz harness (`.fcyr`).
- `scripts/oracle/`: the reference, in Python and MPFR ([its README](../../scripts/oracle/README.md)).
- `rust-old/`: the frozen Rust 1.1.0 crate, which says what the port had to carry. It is read as text and never built.

To add a module:

1. Write its Python model first, from the formula's source.
2. Write `src/<module>.cyr` from that source too, not from the model, and add it to `[lib]`.
3. Give it tests, benches, golden rows and JSON round trips.
4. Run the cleanliness check in [CLAUDE.md](../../CLAUDE.md), then update `state.md` and the CHANGELOG.
