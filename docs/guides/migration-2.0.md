# Migrating from tara 1.x (Rust) to 2.0.0 (Cyrius)

tara 2.0.0 is the Cyrius port of the Rust crate 1.1.0. It has everything 1.1.0 has: all 360 items of its public surface, all 212 of
its tests, its 57 benchmarks and its 3 examples. [ADR 002](../adr/002-port-api-divergences.md) lists every deliberate difference, row
by row, and the rows are cited below. The Rust crate stays on crates.io at 1.1.0 and gets no further releases.

## Getting the library

Name the bundle in your `cyrius.cyml`. `cyrius deps` vendors it into `lib/` with the stdlib modules it needs, and `cyrius build` puts it
before your program, so no `include` is needed. It needs Cyrius 6.7.21 or later.

```toml
[deps]
stdlib = ["alloc", "fmt", "string", "syscalls"]

[deps.tara]
git = "https://github.com/MacCracken/tara.git"
tag = "2.1.0"
modules = ["dist/tara.cyr"]
```

```cyrius
fn main() {
    alloc_init();
    var sun: TaraStellarState;
    if (tara_sse_evolve(&sun, 1.0, TARA_Z_SUN, 4600000000.0) != TARA_ERR_NONE) { return 1; }
    fmt_float(sun.temperature_k, 0);          # 5753
    println(" K");
    return 0;
}
```

| Cargo feature of 1.1.0 | In 2.0.0 |
|---|---|
| `soorat-compat` | part of the one bundle; what a program never calls is left out of it |
| `logging` | build with `-D TARA_LOGGING`, and add `sakshi` to your own stdlib list (row 8) |
| `optics`, `thermal`, `nuclear` | empty in 1.1.0. From 2.1.0 they are [bridges](bridges.md), bundles of their own (row 9) |

The [examples](../examples/) are 1.1.0's three in Cyrius.

## Names

| Rust | Cyrius |
|---|---|
| a module's function, `luminosity::distance_modulus(d)` | `tara_distance_modulus(d)` |
| `sse::zams_radius(m, z)` | `tara_sse_zams_radius(m, z)` |
| `integration::soorat::temperature_to_bv(t)` | `tara_soorat_temperature_to_bv(t)` |
| a type, `StellarState` | `TaraStellarState`, the same fields in the same order |
| a method, `star_type.phase()` | `tara_stellar_type_phase(star_type)` |
| an enum's variant, `SsePhase::WhiteDwarf` | `TARA_SSE_PHASE_WHITE_DWARF` |
| a constant, `constants::T_SUN` | `TARA_T_SUN` |

Names starting with `_tara_` are private to the library.

## Results and errors (rows 2, 14, 17)

A fallible function returns a code, `TARA_ERR_NONE` when it succeeded, and fills its result through a pointer. It takes an
`err: *TaraError`, which may be 0, for the message:

```cyrius
var star: TaraStar;
var why: TaraError;
tara_error_init(&why, 0);
if (tara_star_new(&star, 1.0, 1.0, 5772.0, 1.0, 4600000000.0, TARA_SPECTRAL_CLASS_G, &why) != TARA_ERR_NONE) {
    # why.code is the code, and tara_error_display(&why, &text) appends 1.1.0's text to a TaraBuf
}
tara_error_drop(&why);
```

`TaraError`'s five variants are `TARA_ERR_INVALID_PARAMETER`, `TARA_ERR_MATH`, `TARA_ERR_SPECTRAL`, `TARA_ERR_MODEL` and `TARA_ERR_IO`.
2.0.0 adds `TARA_ERR_OUT_OF_MEMORY`, `TARA_ERR_DESERIALIZE` and `TARA_ERR_BUFFER_TOO_SMALL`. No library function aborts: where Rust's
allocator would end the process, a function returns `TARA_ERR_OUT_OF_MEMORY`. tara does no I/O, so `From<std::io::Error>` is gone (row 3).

## Arguments and results (rows 1, 4, 7, 22, 23)

- **A struct** goes in by pointer, and one that comes out fills your record, which is the first argument:
  `sse::evolve(m, z, t)` becomes `tara_sse_evolve(&state, m, z, t)`.
- **The star's builder** is a record with setters in place of a chain:

  ```cyrius
  var b: TaraStarBuilder;
  var rigel: TaraStar;
  tara_star_builder(&b, 21.0, 78.9, 12100.0, 120000.0, 8000000.0);
  tara_star_builder_luminosity_class(&b, TARA_LUMINOSITY_CLASS_IA);
  var e = tara_star_builder_build(&b, &rigel, 0);
  ```

- **An `Option`** is a 1 or 0 and a pointer: `if (tara_sse_timescales(&t, 1.0, TARA_Z_SUN) == 1) { … }`. In the builder and in
  `tara_star_new`, a spectral class of -1 is none, to be derived from the temperature.
- **Several values** come back as several values: `var one, two, three = tara_pp_branch_fractions(t);`
- **`[f32; 3]`** is a `TaraF32x3` and `[f64; 3]` a `TaraF64x3`, with fields `x`, `y` and `z`.
- **A slice** is a pointer and a count, and a negative count is `TARA_ERR_INVALID_PARAMETER`.

## Enums (rows 6, 19)

An enum is an integer with a fixed `TARA_*` value, and new ones are only ever added at the end: match with a `_ =>` arm. An integer can
hold a number that is no variant. Building, evolving, formatting and writing JSON refuse one with `TARA_ERR_INVALID_PARAMETER`, a function
that answers with a number gives a NaN, and `tara_stellar_type_phase` and `tara_stellar_type_kw` give -1.

## Vectors and strings (rows 5, 21)

A `Vec` or a `String` is a `TaraBuf`, whose `ptr` and `len` you may read. These records own memory: `TaraError`, `TaraHrDiagramPoint`,
`TaraEvolutionTrack`, `TaraSpectralProfile` and `TaraStarField`. Make one with its `_init` (or `_new`, `_default`, `_clone`), and free it
with its `_drop`. Every other function replaces what such a record holds or, when it fails, leaves it as it was.

```cyrius
var m: TaraSseModel;
var o: TaraSseOptions;
var track: TaraBuf;
tara_sse_model_new(&m, TARA_Z_SUN);
tara_sse_options_default(&o);
tara_buf_init(&track, 0);
if (tara_sse_model_evolve_track(&track, &m, 1.0, &ages, 40, &o) == TARA_ERR_NONE) {
    var s: *TaraStellarState = tara_sse_track_at(&track, 39);
}
tara_buf_drop(&track);
```

## JSON (rows 13, 15, 16)

Every type has `_to_json` and `_from_json`. They write 1.1.0's bytes and read its documents, those of 1.0 without the 1.1.0 fields
included. Three things differ:

- A float reads back to the bit. 1.1.0 read one in nine of its own floats one unit in the last place off.
- A document nested past 128 levels, or with a lone surrogate escape in a string, is refused even in a field tara does not have.
- `Debug` text is gone. JSON is the text form of every type.

## Logging (rows 8, 18)

`logging::try_init` is `tara_log_init`, and `try_init_dev` is `tara_log_init_dev`. They read `TARA_LOG` instead of `RUST_LOG`: a level
(`debug`), or `tara=debug`. A directive for one module is refused with a warning. The events are 1.1.0's, sent through the stdlib's
sakshi.

## What comes out different (rows 10, 11, 12, 20)

- **Last digits.** 2.0.0 rounds `exp`, `expm1`, `ln`, `log10`, `pow` and integer powers correctly, where 1.1.0 took its platform's. The
  results are the same on every target, and differ from 1.1.0's in the last digits: by at most 14 units in the last place in SSE's public
  fits, and by at most 5.7 × 10⁻⁸ of the value in a star evolved with winds over 1,056 stars and ages. No star of that grid is of another type.
- **A light helium star.** Without winds, a naked helium star below about 0.32 solar masses is a helium white dwarf for good. 1.1.0 turned it
  back into a burning star after some billion years.

## Speed

Correct rounding costs time: a `pow` takes about 140 ns. The [benchmarks](../benchmarks-rust-v-cyrius.md) set all 57 beside 1.1.0's: 49 of
them take 4 to 23 times as long, and none longer. A star followed with winds to its late phases takes about 7 to 11 ms, where 1.1.0 took
0.8 to 1.7. These are 2.0.1's times: 2.0.0 has slower integer powers, and takes about a sixth
longer for such a star.
Two things help:

- Make one `TaraSseModel` for many stars of one metallicity. The functions that take a `z` make its 92 coefficients again on each call.
- Ask for many ages at once with `tara_sse_model_evolve_track`, which follows the star only once.
