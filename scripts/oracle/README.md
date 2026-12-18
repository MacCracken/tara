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
python3 -I -B scripts/oracle/model_check.py            # the SSE model spells what its Rust twin spells
python3 -I -B scripts/oracle/sse_ref.py                # the model, on MPFR and on glibc, against Hurley's Fortran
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
| `emit/` | one emitter per golden module, each returning its rows |
| `gen.py`, `digests.txt` | the golden corpus and the generated Cyrius files; the corpus is never committed, its digests are |
| `cr_verify.py` | probe P2: ganita's tier against MPFR over tara's arguments, SSE's logged ones included |
| `model/` | the accurate models, one module per Rust module: SSE (`sse`, `giant`, `track`, `hrdiag`, `evolv`); `jsontext` and `jsonread`, how serde_json writes and reads the 26 types; `logfilter`, the level a `TARA_LOG` list gives. `num` holds the primitives and their backends: MPFR, or 1.1.0's glibc |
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
| `json` | 2,219 | A | what serde_json writes, and what it reads: scalars, `TaraError`, and `StarBuilder` for the struct forms, with 750 documents of changed bytes |
| `logging` | 446 | A | the level each `TARA_LOG` value gives |

`tests/parity.tcyr` replays the modules at 0 ulp, all but `logging`, which is `tests/logging.tcyr`'s. The thirteen consts with no row are named in `gen.py`'s `SKIP`: twelve
views of `XG`, and `StellarType`'s variant list, which the enum carries.

**`sse_ref.py` needs gfortran and the network once**: it checks every Fortran file against its pinned sha256, and
`fortran/fetch.py` downloads what is missing. Its grids are measured (class F). Only a stellar type that disagrees fails it.
