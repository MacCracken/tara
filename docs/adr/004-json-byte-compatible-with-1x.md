# 004 — JSON byte-compatible with 1.x

**Status**: Accepted (D6), its forms verified by P3
**Date**: 2026-12-18

## Context

1.1.0 derives serde on 26 types, and stored documents exist in 1.x's form. Cyrius's `#derive` JSON has no `default`,
`Option` or tagged-enum forms.

## Decision

Hand-written codecs on bayan's value tree, byte-compatible with 1.x's serde_json output in both directions, for every
value its reader keeps:

- field names and order as declared, `StarBuilder`'s private fields included;
- unit enums as their variant names (`"G"`, `"MainSequence"`); `TaraError` externally tagged
  (`{"InvalidParameter":"…"}`); `Option` as `null` or the value;
- `#[serde(default)]`: a 1.0.x `StellarState` without `stellar_type`, `mass_solar` or `core_mass_solar` reads with their
  defaults, and `SseOptions` without `reimers_eta` or `helium_wind` reads 0.5. The same holds in the array form, where the
  fields an array stops short of take their defaults if all of them have one;
- floats as their shortest round-trip text, binary64 or binary32 by the field's type (`bayan_f64_to_json_serde`,
  `bayan_f32_to_json_serde`); a non-finite float writes `null`, which no reader takes. Large exponents are written
  `1.5e+16`, with the sign.

**The versions that define 1.x's bytes**, recorded from `rust-old/Cargo.lock` so they outlive it (the lockfile is not
tracked in git):

| Crate | Version | sha256 in the lockfile |
|---|---|---|
| serde | 1.0.230 | `8437a8b4601ee770ce0c773480d21c760ee62f8fd64acfa662c4ab70a984f7a9` |
| serde_json | 1.0.157 | `debc07d7854b58dfc9e9b75c1ed833dbc8fa7e5a1458fc0c7e33d217567eb9cc` |
| zmij (serde_json's float formatter) | 1.0.23 | `29666d0abbfad1e3dc4dcf6144730dd3a3ab225bbbdac83319345b1b44ccfc1b` |

## Consequences

- **Positive** — 1.x documents read unchanged, and a soorat consumer sees the same bytes.
- **Negative** — 26 codecs to write and test by hand; each type needs a byte round-trip test.

## P3's result (2026-12-18)

1,644 documents of the 26 types, written by the model from their recorded Rust declarations, came back byte for byte through
bayan's tree and printers on the three targets, and so did 80,040 single values. The model's float text equals 25,837 values
recorded from serde_json with zmij 1.0.23 ([port-parity.md](../development/port-parity.md), P3).

## As built (M1 part 2, 2026-12-18)

- **`src/json.cyr`** holds the parts: writers on a `TaraBuf`, and readers on bayan's tree. A codec is a list of fields; its
  reader keeps the first thing wrong and answers once at the end, with a message that names the field or the byte.
- **The reader's rules are serde's**, transcribed from the sources of serde_json 1.0.157 and serde_derive 1.0.230
  (`scripts/oracle/model/jsonread.py`), read as text: an object by name or an array by position, a repeated field refused
  and an unknown one passed over, `Option` absent from an object but not from an array, a unit variant as `"G"` or
  `{"G":null}`, an integer field without a point, and no number that overflows. The golden module `json` held 2,219 rows at this
  part, 908 of them refusals; each later type adds its documents.
- **Two things bayan refuses and serde passes over** are in ADR 002 row 16. The sibling ports list three more, which bayan
  1.11 and its parse options have since settled: an integer `-0`, integers past i64, and repeated keys in a member nobody reads.
- **A read frees everything it took.** The tree lives in blocks of the freelist that go back together (`TaraRegion`), so it
  takes nothing from the stdlib's heap, which never frees.
- `TaraError`'s codec is in `json.cyr`, not `error.cyr`, because the reader's record has to be declared first.

## Alternatives considered

- **`#derive` JSON.** Rejected for the missing forms above, and because it writes f32 fields widened.
