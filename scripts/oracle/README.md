# scripts/oracle — tara's reference

The reference is **accuracy** ([ADR 001](../../docs/adr/001-cyrius-port-rust-spec-accuracy-reference.md)): a golden value
is the spec's formula in the spec's operation order, in binary64 with correctly rounded primitives. Rust 1.1.0 says what
to port and is read as text; nothing here compiles or runs it. Python 3 standard library and MPFR through ctypes only.

```sh
python3 -I -B scripts/oracle/mpfr_ref.py               # the MPFR binding's self-checks
python3 -I -B scripts/oracle/spec_facts.py --check .   # the record equals rust-old/, and rust-old/ is unedited
python3 -I -B scripts/oracle/gen.py --write .          # write tests/golden/ before `cyrius test`
python3 -I -B scripts/oracle/gen.py --check .          # every generated file is current
python3 -I -B scripts/oracle/gen.py --digests .        # the corpus matches digests.txt
python3 -I -B scripts/oracle/mpfr_ref.py --check .     # every single-primitive class-C row against MPFR
python3 -I -B scripts/oracle/cr_verify.py --quick      # ganita's correctly rounded tier on three targets
python3 -I -B scripts/oracle/model_check.py            # the model spells what its Rust twin spells
python3 -I -B scripts/oracle/sse_ref.py                # the model, on MPFR and on glibc, against Hurley's Fortran
python3 -I -B scripts/oracle/glibc_diff.py             # the closed-form physics on 1.1.0's glibc against MPFR (measured)
python3 -I -B scripts/literals.py --check .            # every float literal in src/ has the spec's value
bash scripts/probes/run.sh                             # the gated probes (P1, P3, P7)
python3 -I -B scripts/surface_parity.py .              # 1.1.0's public surface under D4's names
python3 -I -B scripts/rust_test_ledger.py . --check    # every Rust test accounted for
python3 -I -B scripts/upstream_ledger.py --check       # the plan's §10 against src/ and ../cyrius
bash scripts/gates.sh                                  # all of these, and the toolchain's gates on three targets
```

| File | What it holds |
|---|---|
| `mpfr_ref.py` | `exp`, `expm1`, `log`, `log10`, `pow`, `powi` and decimal texts, each rounded once |
| `golden.py` | the golden row format (its docstring is the specification), and Rust's `{}` text of a float by exact search |
| `rustsrc.py` | the readers of `rust-old/`: a tokenizer and an item parser that raise on any form they do not know |
| `spec_facts.py`, `spec_facts.txt` | the readers' recorded answers (D12). Every tool reads the record, so deleting `rust-old/` breaks nothing |
| `milestones.py` | which milestone carries each spec item, and `LANDED`, the modules whose surface and tests are due |
| `emit/` | the emitters of the golden rows. `physics.py` finds every public function on plain values in the spec's record and calls it on a grid made from its parameters' names (SSE's grids are `sse.py`'s, `sse_giant.py`'s, `sse_hrdiag.py`'s and `sse_evolv.py`'s, with the fits' break points and the phases' edges read from the running model), so a landed function cannot be left out, and one it has no grid for is an error. `optics.py`, `thermal.py` and `nuclear.py` have the bridges to prakash, ushma and kimiya. `examples.py` gives what the examples print |
| `gen.py`, `digests.txt` | the golden corpus, the generated Cyrius files and `docs/examples/*.expected`; the corpus is never committed, its digests are |
| `cr_verify.py` | probe P2: ganita's tier against MPFR over tara's arguments, SSE's logged ones included |
| `model/` | the accurate models, one module per Rust module: the closed-form physics (`star`, `classification`, `luminosity`, `atmosphere`, `spectral`, `bridge`, `nucleosynthesis`, `evolution`); SSE (`sse`, `giant`, `track`, `hrdiag`, `evolv`); `soorat`; `optics`, `thermal` and `nuclear`, the bridges to prakash, ushma and kimiya (ADRs 007 to 009), written from the published formulas; `jsontext` and `jsonread`, how serde_json writes and reads the 26 types; `logfilter`, the level a `TARA_LOG` list gives. `num` holds the primitives and their backends: MPFR, or 1.1.0's glibc |
| `model_check.py` | each model function against its Rust twin's literals and calls |
| `fortran/`, `sse_ref.py` | Hurley's SSE at pinned hashes (fetched, never committed), its driver, and the comparison (P4, P6) |

**To change a generated file**, change the generator: `--write`, read the diff, then `--record` and commit `digests.txt`.
**To read something new from the spec**, add a `@fact` reader to `rustsrc.py`, then `spec_facts.py --freeze .`.

## The golden corpus

| Module | Rows | Class | What it is |
|---|---:|---|---|
| `constants` | 630 | A | every const of the spec, table cells one by one, and pi |
| `math` | 5,025 | A, B, C | `exp`, `exp_m1`, `ln`, `log10`, `powf`, `powi`, `sqrt`, and Rust's `max` / `min` / `clamp` / `is_nan` / `is_finite`: specials, hard cases, ties, tara's ranges and a sample of what the SSE model passes |
| `error` | 279 | A | `TaraError`'s Display text, and the message of a rejected value |
| `json` | 4,046 | A | what serde_json writes, and what it reads: scalars, `TaraError`, `StarBuilder` for the struct forms at length, and documents of every other type, with serde's field defaults, nested arrays and f32s |
| `logging` | 446 | A | the level each `TARA_LOG` value gives |
| `star` | 1,041 | A | `Star::new`, `Star::sun` and `StarBuilder::build`: the star, or the message of what is refused |
| `classification` | 3,853 | A | spectral class and subclass, luminosity class, HR region, the MK string |
| `luminosity` | 4,070 | C | the nine functions |
| `atmosphere` | 3,249 | B, C | the eight functions |
| `spectral` | 4,661 | B, C | the eight functions, the Planck function at its two branch points among them |
| `bridge` | 1,164 | B, C | the six conversions |
| `nucleosynthesis` | 1,547 | A, B, C | the rates, the dominant process and the pp chain's shares |
| `evolution` | 2,163 | A, B, C | mass-luminosity, lifetime, remnants, and the phase at each fraction of a star's own lifetime where it changes |
| `sse` | 39,231 | B, C, T | `sse.rs`'s landed functions: 25 public ones and the seventeen private fits under them, over mass, metallicity and age, on every break point of the fits and one ulp to each side; the rebuilt constant-mass grid (1,104 rows) 1.1.0's 32 pinned rows; and 64 tracks, each by a digest of all its states |
| `sse_giant` | 15,855 | C | `giant.rs`: the 92 coefficients of a metallicity whole, and each fit on them |
| `sse_track` | 8,886 | C | `star.f` whole, 33 numbers a row, over types 0 to 15, on each mass and current mass where it branches |
| `sse_hrdiag` | 28,104 | B, C | `hrdiag.rs`: whole lives of 37 stars at each of six metallicities, with ages on every phase's edge and one ulp to each side, and each function under them |
| `sse_evolv` | 11,145 | C, T | `evolv.rs`: 1,233 trajectories of 334,740 steps, each by its number of steps and of radius-control rounds, a digest of every field of every step, one step whole and the star at the end; `hrdiag` as it changes a star, on calls sampled from such runs and on every edge; the wind and the time step |
| `soorat` | 1,281 | B, C, T | `soorat.rs`: colours and B-V over 1,000 to 40,000 K and on every edge, HR points, stars of a field, tracks and spectra, each whole by a digest of its lists; and `x as f32` at its ties and ends |

`tests/parity.tcyr` replays the modules at 0 ulp, all but `logging`, which is `tests/logging.tcyr`'s. The thirteen consts with no row are named in `gen.py`'s `SKIP`: twelve
views of `XG`, and `StellarType`'s variant list, which the enum carries.

**`sse_ref.py` needs gfortran and the network once**: it checks every Fortran file against its pinned sha256, and
`fortran/fetch.py` downloads what is missing. Its grids are measured (class F). Only a stellar type that disagrees fails it.
