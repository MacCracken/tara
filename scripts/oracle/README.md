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
python3 -I -B scripts/literals.py --check .            # every float literal in src/ has the spec's value
bash scripts/probes/run.sh                             # the gated probes (P1, P7)
```

| File | What it holds |
|---|---|
| `mpfr_ref.py` | `exp`, `expm1`, `log`, `log10`, `pow`, `powi` and decimal texts, each rounded once |
| `golden.py` | the golden row format (its docstring is the specification), and Rust's `{}` text of a float by exact search |
| `rustsrc.py` | the readers of `rust-old/`: a tokenizer and an item parser that raise on any form they do not know |
| `spec_facts.py`, `spec_facts.txt` | the readers' recorded answers (D12). Every tool reads the record, so deleting `rust-old/` breaks nothing |
| `gen.py`, `digests.txt` | the golden corpus and the generated Cyrius files; the corpus is never committed, its digests are |
| `cr_verify.py` | probe P2: ganita's tier against MPFR over tara's arguments |

**To change a generated file**, change the generator: `--write`, read the diff, then `--record` and commit `digests.txt`.
**To read something new from the spec**, add a `@fact` reader to `rustsrc.py`, then `spec_facts.py --freeze .`.

## The golden corpus

| Module | Rows | Class | What it is |
|---|---:|---|---|
| `constants` | 630 | A | every const of the spec, table cells one by one, and pi |

`tests/parity.tcyr` replays every module at 0 ulp. The thirteen consts with no row are named in `gen.py`'s `SKIP`: twelve
views of `XG`, and `StellarType`'s variant list, which the enum carries.

Still to come in M0: the SSE model (`model/`), `libm_model.py` and the Fortran comparison (part 3).
