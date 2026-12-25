# The bridges

A bridge is a bundle of its own that joins tara to another AGNOS library and answers what neither answers alone
([ADR 006](../adr/006-how-bridges-are-built.md)). A program that uses none pays nothing for them.

| Bundle | Feature name | Adds | Stands on |
|---|---|---|---|
| `dist/tara-optics.cyr` | `optics` | a star's colour by the CIE standard observer, and how bright it looks | prakash 2.16.0 |
| `dist/tara-thermal.cyr` | `thermal` | how much of the gas in a star's atmosphere is ionised and excited | ushma 2.1.0 |
| `dist/tara-nuclear.cyr` | `nuclear` | hydrogen's lines, the weight of a gas, the energy of a burning, and a supernova's nickel | kimiya 2.1.0 |

## Getting one

List the bridge after the core, beside the library it stands on:

```toml
[deps.prakash]
git = "https://github.com/MacCracken/prakash.git"
tag = "2.16.0"
modules = ["dist/prakash.cyr"]

[deps.tara]
git = "https://github.com/MacCracken/tara.git"
tag = "2.2.0"
modules = ["dist/tara.cyr", "dist/tara-optics.cyr"]
```

For `thermal` it is ushma, at tag `2.1.0` with `modules = ["dist/ushma.cyr"]`, and `"dist/tara-thermal.cyr"`. For `nuclear` it is kimiya, at tag
`2.1.0` with `modules = ["dist/kimiya.cyr"]`, and `"dist/tara-nuclear.cyr"`. Each of the two brings hisab 3.6.0 with it. The three libraries are
built for cyrius 6.7.24 at these tags, so a program with a bridge pins that or later.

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
are the same bits on every target.

The first call has prakash make the observer's table, on the heap that the stdlib's `alloc` draws from, and keeps a copy in memory of tara's own.
So the bridge needs nothing done after an `alloc_reset`, or after the reset of an arena that the table was made in (`alloc_push`). That holds too when the
program called prakash first and the table was lost before the bridge's first call: the bridge sees it, and calls `prakash_reset_caches` itself. prakash's
own functions do not look, so a program that calls them calls `prakash_reset_caches` after either, before it calls prakash again.

One program has something to do before its first call to the bridge: where its own allocator held the table and gave that memory back to the system, it
calls `prakash_reset_caches`. The bridge cannot look at memory that is no longer there, and the program would crash.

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

## nuclear

```cyrius
var lines: TaraBuf;
tara_buf_init(&lines, 0);
tara_nuclear_hydrogen_lines(&lines, KM_SPECTRAL_SERIES_BALMER, 380.0, 750.0);      # the seven visible ones, H-alpha first
tara_spectral_profile_from_star_blackbody(&profile, &sun, 380.0, 750.0, 200, lines.ptr, lines.len);
```

| Function | Gives |
|---|---|
| `tara_nuclear_hydrogen_lines` | the vacuum wavelengths (nm) of a series of hydrogen within a range, for a spectral profile |
| `tara_nuclear_mean_molecular_weight` | the mean molecular weight of a mixture, neutral or wholly ionised, for `tara_scale_height` |
| `tara_nuclear_process_energy_mev` | the energy of one hydrogen or helium burning, from the masses before and after |
| `tara_nuclear_nickel_decay` | what is left of a supernova's nickel-56 at an age, its cobalt and iron, and the power in W |

A mixture is two arrays, atomic numbers and mass fractions: `{1, 2, 8}` and `{0.70, 0.28, 0.02}` give 1.31 for the Sun's atmosphere and 0.62
for its ionised inside. The wavelengths are Bohr's, 0.01 nm from the measured ones. The nickel's power is what the decays give to the cloud, neutrinos
left out. It is the supernova's light while the cloud holds the gamma rays, for about the first year; afterwards more and more of them leave.

[supernova.cyr](../examples/supernova.cyr) follows the nickel of SN 1987A for 640 days.
