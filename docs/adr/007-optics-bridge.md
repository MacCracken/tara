# 007 — The optics bridge: what a star looks like

**Status**: Accepted (the maintainer, 2026-12-18: "Accept all")
**Date**: 2026-12-18

## Context

tara has a star's spectrum, and for its colour only a fit made for drawing (`tara_soorat_temperature_to_rgb`). It cannot say how bright
a star looks to an eye. prakash has the CIE 1931 observer, which is what both need.

## Decision

`src/optics.cyr`, on prakash 2.15.3. The spectrum is tara's own Planck function and the observer prakash's table, from 380 to 780 nm in
steps of 5.

| Function | Gives |
|---|---|
| `tara_optics_blackbody_xyz(out, temperature_k)` | the CIE XYZ of a black body, with Y = 1 |
| `tara_optics_blackbody_chromaticity(temperature_k)` | its x and y |
| `tara_optics_blackbody_srgb(out, temperature_k)` | its sRGB colour, the brightest part 1 |
| `tara_optics_luminous_efficacy(temperature_k)` | lumens for each watt it radiates |
| `tara_optics_illuminance(star, distance_pc)` | the light of a star at a distance, in lux |

The probe gave the Sun 92.0 lm/W and 125,267 lux above the air at 1 au; published values are about 93 and 127,000 to 133,000.

prakash's table was compared with the CIE's own file before anything stood on it. One of its 243 cells was wrong, by 6 × 10⁻⁵, which moves the
Sun's x by 6 × 10⁻⁷. prakash 2.15.3 corrects it, and the bridge stands on that ([record](../development/port-parity.md)).

## Alternatives considered

- **prakash's own `planck_radiance`, colour fit and `br_stellar_*` functions.** tara has each of them, correctly rounded: prakash's Planck
  function was 5 units in the last place off in the probe.
- **Starlight through the air** (`atm_atmospheric_transmittance`). It uses the compiler's `exp`, so its bits are not promised. It can
  follow when prakash rounds correctly.
- **What a telescope resolves** (`airy_first_zero`). It is one division, and has nothing of a star in it.

## Since 2.2.0 (2026-12-24)

- **The observer's table is copied, once, into static memory of tara's.** prakash makes it with `alloc` and keeps its address. When it is made inside an
  allocation scope (`alloc_push`), the table goes with the scope: with zeros written over that memory, the Sun came out black. After an `alloc_reset` the
  same held, and the program had to call `prakash_reset_caches`.
- **The table is checked before the copy is kept**, because a bad copy would stay for the life of the process. A program can have prakash make the table,
  lose it to an `alloc_reset` or an arena's reset, and only then call the bridge. So the bridge adds up the table's 243 numbers as integers and
  compares the sum with a recorded one. Where they differ it calls `prakash_reset_caches` and takes the table again. It does not call it every time:
  that would drop tables which the program had prakash make outside its scopes so as to keep them, and prakash allows no such call while another
  thread uses it. When a release of prakash changes the table, `tests/optics.tcyr` fails until the sum is recorded anew.
- **One case the check does not cover**, and the [guide](../guides/bridges.md#optics) says what a program does about it. Memory that an allocator has
  given back to the system cannot be read, so looking at a table there ends the program.
- **prakash is asked for the table up to eight times before memory counts as refused.** When threads make the first call together on a lost table, the
  `prakash_reset_caches` of one can fall between the two reads that `cie_1931_table` makes of its pointer for another. That one gets 0, the same as for
  refused memory. Each such 0 takes another thread's reset, and a call to the bridge makes one at most, so eight in a row need eight other resets, each
  in that one moment. Memory that is really refused is still reported, after eight requests.
- **prakash 2.16.0** changes nothing that the bridge reads: its 1,716 golden rows are the same.
- **Starlight through the air is still not carried.** prakash's colour conversions round correctly since 2.16.0, but `atm_air_mass` and
  `atm_atmospheric_transmittance` still call the compiler's `cos`, `pow` and `exp`. The optical depths are plain arithmetic.
