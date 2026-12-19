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
