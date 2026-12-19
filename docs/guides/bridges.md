# The bridges

A bridge is a bundle of its own that joins tara to another AGNOS library and answers what neither answers alone
([ADR 006](../adr/006-how-bridges-are-built.md)). A program that uses none pays nothing for them.

| Bundle | Feature name | Adds | Stands on |
|---|---|---|---|
| `dist/tara-optics.cyr` | `optics` | a star's colour by the CIE standard observer, and how bright it looks | prakash 2.15.3 |
| `dist/tara-thermal.cyr` | `thermal` | how much of the gas in a star's atmosphere is ionised and excited | ushma 2.0.1 |

`nuclear` (kimiya) follows in 2.1.0.

## Getting one

List the bridge after the core, beside the library it stands on:

```toml
[deps.prakash]
git = "https://github.com/MacCracken/prakash.git"
tag = "2.15.3"
modules = ["dist/prakash.cyr"]

[deps.tara]
git = "https://github.com/MacCracken/tara.git"
tag = "2.1.0"
modules = ["dist/tara.cyr", "dist/tara-optics.cyr"]
```

For `thermal` it is ushma, at tag `2.0.1` with `modules = ["dist/ushma.cyr"]`, and `"dist/tara-thermal.cyr"`. ushma brings hisab with it.
The compiler then warns twice that hisab defines `f64_fmod` and `f64_copysign`, names the stdlib took up later. tara calls neither.

## optics

```cyrius
var colour: TaraF32x3;
tara_optics_blackbody_srgb(&colour, 9940.0);                      # Sirius: 0.81, 0.85 and 1
var lumens: f64 = tara_optics_luminous_efficacy(TARA_T_SUN);       # 92 lumens for each watt of sunlight
```

| Function | Gives |
|---|---|
| `tara_optics_blackbody_xyz` | the CIE 1931 X, Y and Z of a temperature, with Y = 1 |
| `tara_optics_blackbody_chromaticity` | its x and y |
| `tara_optics_blackbody_srgb` | its sRGB colour, the brightest part 1 |
| `tara_optics_luminous_efficacy` | lumens for each watt radiated |
| `tara_optics_illuminance` | the light of a star at a distance in parsecs, in lux |

The colour is measured, not fitted: use it where colours are compared, and `tara_soorat_temperature_to_rgb` where they are only drawn. Results
are the same bits on every target. The observer's table is made once, on the heap that the stdlib's `alloc` draws from; a program that calls
`alloc_reset` calls prakash's `prakash_reset_caches` after it.

[starlight.cyr](../examples/starlight.cyr) prints five stars this way.

## thermal

```cyrius
var ions: f64 = tara_thermal_hydrogen_ionization(9600.0, 20.0);   # half of all hydrogen, at 20 Pa of electrons
var lines: f64 = tara_thermal_balmer_strength(9870.0, 20.0);      # where the Balmer lines are strongest: class A
```

| Function | Gives |
|---|---|
| `tara_thermal_saha_ratio` | an element's ions over its atoms, from its partition functions |
| `tara_thermal_hydrogen_ionization` | the ionised share of hydrogen |
| `tara_thermal_hydrogen_excitation` | the share of neutral hydrogen in its second level |
| `tara_thermal_balmer_strength` | the share of all hydrogen that can absorb the Balmer lines |

Temperatures are in K and the electrons' pressure in Pa: about 1.5 in the Sun's atmosphere, and 20 is a usual value for hotter stars. The gas is
taken to be thin and in equilibrium, as an atmosphere is. Deep inside a star pressure ionises too, and these functions say too little.

[hydrogen_lines.cyr](../examples/hydrogen_lines.cyr) follows hydrogen from class M to class B.
