# 006 — How the bridges are built

**Status**: Accepted (the maintainer, 2026-12-18: "Accept all")
**Date**: 2026-12-18

## Context

D5 kept three names that 1.0.0 reserved: `optics` for prakash, `thermal` for ushma and `nuclear` for kimiya. 1.0.0 declared the three
libraries and never called them, so nothing says what the bridges were to do. All three are Cyrius libraries now. This record is about
what the bridges have in common; 007, 008 and 009 say what each carries.

A probe on 2026-12-18 built tara 2.0.1 with prakash 2.15.2, ushma 2.0.1, kimiya 2.0.2 and hisab, at tara's pin:

- They fit in one program. No name of tara's is anyone else's, and tara's results are the same. With dead code removed it is 281 KB.
- The two duplicate names are between hisab and the stdlib (`f64_fmod`, `f64_copysign`). Nothing tara calls uses either.
- ushma and kimiya round correctly, as tara does. prakash uses the compiler's `exp`, `ln` and `pow`, which do not, and its records are
  made on the heap that is never freed.

## Decision

- **A bridge answers what neither library answers alone.** It does not rename a sibling's function, nor offer a second version of one of
  tara's.
- **The same bits on every target, as everywhere in tara.** A bridge calls only sibling functions that keep that promise: prakash's
  tables and plain arithmetic, and not its `exp`, `ln` or `pow`. The suites prove it on three targets.
- **No leaks and no aborts**: a bridge calls nothing that allocates for each call.
- **The core does not change.** Each bridge is one file and one bundle, `dist/tara-<name>.cyr`, which a program lists after
  `dist/tara.cyr` beside the sibling's own dependency. Who uses none pays nothing.
- **In `cyrius.cyml`**: an optional `[deps.<sibling>]` at a released tag, `[features] <name> = ["<sibling>"]` and `[lib.<name>]`. hisab
  comes with ushma and kimiya, at the tag they pin. `lib/` holds all four, as the siblings' do: about 6.7 MB more in the repository.
- **Checked as the rest**: a Python model written first from the published formula, golden rows at 0 ulp, tests against published values,
  benchmarks, JSON for a new type, and an example. The gates build the bridges on three targets and accept hisab's two warnings, by name
  and no others.

## Consequences

- **Positive** — consumers get the three names that have been reserved since 1.0.0, and the core stays free of dependencies.
- **Negative** — `cyrius distlib --all` writes the bridge bundles and then exits 1, because a bridge does not compile without the core.
  `distlib --check`, which the gates and the release run, passes. The zugot recipe must not use `--all` once it moves to 2.1.0.
- **Negative** — a sibling's new release reaches tara only when its tag is moved here. hisab's is expected after the cyrius 6.7 closeout, and
  with it its two warnings end.

## Alternatives considered

- **Bundles that carry the core too**, as tanmatra's `optics` does. A program that wants two bridges would have the core twice.
- **The bridges in the core bundle.** Every consumer would need three more libraries.
- **tanmatra for `nuclear`.** It has the better nuclear tables, but the reserved name is kimiya's (D5).
