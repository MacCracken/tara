# Tara Roadmap

> Open work only, by release window. What shipped is in the [CHANGELOG](../../CHANGELOG.md), and how each part was checked in
> [`state.md`](state.md). A finished item leaves this file.

| Window | Theme | Stands on |
|---|---|---|
| [2.2.x](#22x--envelope-and-spin) | Envelope and spin | — |
| [2.3.x](#23x--other-winds) | Other winds | — |
| [2.4.x](#24x--burning-rates) | Burning rates | — |
| [2.5.x](#25x--remnants) | Remnants | — |
| [2.6.x](#26x--detached-binaries) | Detached binaries | 2.2: envelopes and spin |
| [2.7.x](#27x--mass-transfer) | Mass transfer | 2.6: the orbit |
| [2.8.x](#28x--common-envelopes) | Common envelopes | 2.2: envelope masses; 2.7: unstable transfer |
| [2.9.x](#29x--supernova-kicks) | Supernova kicks | 2.5: how much falls back; 2.6: the orbit |
| [2.10.x](#210x--populations) | Populations | 2.9: random numbers |
| [2.11.x](#211x--compact-objects) | Compact objects | 2.2: spin; 2.5: remnant masses |
| [2.12.x](#212x--photometry) | Photometry | — |
| [2.13.x](#213x--yields) | Yields | 2.5: remnant masses |
| [2.x.x](#2xx--not-yet-scheduled) | Not yet scheduled | |

2.3, 2.4, 2.5 and 2.12 stand on nothing open, so any of them can move up.

## What every release keeps

- **A window is one minor line.** 2.y.0 brings its theme, in parts that each end for the maintainer to commit. 2.y.1 and later repair
  it, or make it faster with every bit the same, as 2.1.1 did.
- **Nothing here breaks 2.x**: no function goes away or is called differently. A breaking change would be 3.0, and none is planned.
- **SSE's own prescriptions stay the default.** Another one is a choice in the options, and enums are append-only.
- **Each model change lands with its own ADR, golden rows and benchmark numbers**, and its Python model is written first. A result that
  changes on purpose also gets a migration note; only 2.4.x plans one.
- **JSON written by any earlier version still reads.** When a record gains a field, its ADR says what a document without it means
  ([ADR 004](../adr/004-json-byte-compatible-with-1x.md)).

## Upkeep — with whichever release comes next

- The maintainer deletes `rust-old/`, which nothing needs since the 2.0.1 audit. The documents that speak of it follow; that audit's
  record in [`state.md`](state.md) lists them.
- crates.io gets a notice that 1.1.0 is the last Rust release (D16).
- When hisab is updated, after the cyrius 6.7 closeout: the pins of ushma, kimiya and hisab move here as they are released, and the gates
  stop letting off hisab's two duplicate names.

## 2.2.x — Envelope and spin

What SSE works out beside a star's evolution, and the port has left out so far. Neither changes what a single star weighs or how it
shines. Hurley's `mrenv.f` and `evolv1.f` are among the files [ADR 005](../adr/005-sse-references.md) pins, so both can be measured against them.

- Convective envelope mass, radius and gyration radius (SSE `mrenv`)
- Stellar spin and magnetic braking (SSE `evolv1`'s spin terms)

## 2.3.x — Other winds

Alternatives to SSE's own winds, as choices in the options:

- Bloecker (1995) AGB mass loss
- Vink et al. (2001) OB star line-driven winds
- Nugis & Lamers (2000) Wolf-Rayet winds
- de Jager et al. (1988) general fallback prescription

## 2.4.x — Burning rates

- Full non-resonant (Gamow) rate forms with screening for `pp_chain_rate` and `cno_cycle_rate`, valid across 5–50 MK, in place of the
  local power laws. The results of both functions change.

## 2.5.x — Remnants

- Fryer et al. (2012) rapid and delayed core-collapse remnant masses
- Pair-instability and pulsational pair-instability supernova mass gaps
- Cummings et al. (2018) white dwarf initial-final mass relation
- Metallicity-dependent remnant type boundaries

## 2.6.x — Detached binaries

Two stars that change each other's orbit and spin but do not touch: the first part of Hurley, Tout & Pols (2002), BSE. Two decisions come
first: the reference code to pin, as ADR 005 did for SSE, and what the orbit takes from falak, which owns orbital mechanics and
plans a bridge to tara.

- Orbital evolution under mass loss by winds
- Tidal circularization and synchronization (Zahn 1977)
- Magnetic braking (Rappaport et al. 1983)
- Gravitational waves: chirp mass and the Peters (1964) inspiral

## 2.7.x — Mass transfer

The rest of BSE's fitting formulae, for stars that touch:

- Roche lobe overflow (RLOF) and its stability criteria
- Mass transfer rates (thermal, nuclear and dynamical timescale)
- Orbital evolution under mass transfer

## 2.8.x — Common envelopes

- Alpha-lambda formalism (Webbink 1984, de Kool 1990)
- Binding energy parameter λ (tabulated or from structure models)
- Energy balance with the enthalpy option (Ivanova et al. 2013)

## 2.9.x — Supernova kicks

Kicks are drawn at random, so the window starts with a seeded generator that gives the same numbers on every target. Hurley's `kick.f` is
among the files ADR 005 pins.

- Maxwellian kick distribution (Hobbs et al. 2005, σ = 265 km/s)
- Reduced kicks for electron-capture supernovae
- Fallback-modulated kicks for black holes (Fryer et al. 2012)

## 2.10.x — Populations

- Initial mass function sampling: Kroupa (2001), Chabrier (2003), Salpeter (1955)
- Isochrone generation from evolutionary tracks, which needs no random numbers and can come first

## 2.11.x — Compact objects

- Equation of state: electron degeneracy, Coulomb corrections and neutron star matter, which the structures below stand on
- White dwarf mass-radius relation (Hamada & Salpeter 1961, Chandrasekhar theory)
- White dwarf cooling curves (Mestel theory, Fontaine et al. 2001)
- Neutron star mass-radius from the TOV equation, with a choice of equation of state
- Black hole Kerr parameter from angular momentum conservation

## 2.12.x — Photometry

- Filter response curves: Johnson-Cousins UBVRI, 2MASS JHK, SDSS ugriz, Gaia G/BP/RP
- SED convolution with a filter's response, for synthetic magnitudes
- Photometric system conversions
- Interstellar extinction: Cardelli, Clayton & Mathis (1989), Fitzpatrick (1999)

## 2.13.x — Yields

- AGB yields (Karakas & Lattanzio 2014)
- Massive star yields (Nomoto et al. 2013, Limongi & Chieffi 2018)
- Type Ia yields (Iwamoto et al. 1999)

## 2.x.x — Not yet scheduled

Each gets a window of its own when a consumer asks for it, or when what it stands on is there:

- Pulsation and variability: the Cepheid and RR Lyrae instability strip, and the period-luminosity relation (in a filter's band after 2.12)
- Pre-main-sequence evolution (Hayashi tracks, Kelvin-Helmholtz contraction)
- Opacity tables: OPAL (Iglesias & Rogers 1996), Ferguson et al. (2005)
- Stellar rotation and rotational mixing (Heger et al. 2000), after 2.2's spin
- Circumstellar envelopes and AGB dust formation, after 2.3's AGB winds
- Starlight through the air, in the `optics` bridge, once prakash rounds correctly ([ADR 007](../adr/007-optics-bridge.md))
