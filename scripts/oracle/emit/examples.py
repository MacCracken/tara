"""What the examples print (docs/examples/*.expected): 1.1.0's three, examples/*.rs, transcribed, and tara's own `starlight`,
`hydrogen_lines` and `supernova`, on the accurate models.

Python's `f` format rounds a double's exact value half to even, as Rust's does. Rust's `{:.4e}` has neither a plus sign nor a
leading zero in its exponent. A derived Debug writes a variant's name without regard to the width asked for, so the last
column of the crossover table is not aligned. star_basics ends with a part of its own, the refusal of a star there cannot be.
"""
import rustsrc as R
from model import classification, evolution, luminosity, nuclear, nucleosynthesis, num, optics, spectral, thermal
from model import star as stars

K = {n: v for n, _, _, v, _ in R.consts("constants.rs")}


def power(x, places, width=0):
    """Rust's `{:>width.placese}`."""
    mantissa, exponent = f"{x:.{places}e}".split("e")
    return f"{mantissa}e{int(exponent)}".rjust(width)


def star_basics():
    out = []
    mk = lambda s: f"Classification: {classification.format_classification(s[2], s[7])}"
    life = lambda s: f"Main-sequence lifetime: {power(evolution.main_sequence_lifetime(s[0]), 2)} yr"
    remnant = lambda s: f"Remnant type: {evolution.remnant_type(s[0])}"
    sun = stars.Star.sun()
    abs_mag = luminosity.absolute_bolometric_magnitude(sun[3])
    out += ["=== The Sun ===", mk(sun), f"Temperature: {sun[2]:.0f} K", f"Luminosity: {sun[3]:.2f} L_sun", f"Absolute magnitude: {abs_mag:.2f}", life(sun),
            f"Evolutionary phase: {evolution.evolutionary_phase(sun[0], sun[4])}", remnant(sun)]
    rigel = stars.Star.builder(21.0, 78.9, 12100.0, 120000.0, 8e6).luminosity_class("Ia").metallicity(-0.06).build()
    out += ["", "=== Rigel (approximation) ===", mk(rigel), f"Mass: {rigel[0]:.1f} M_sun", life(rigel), remnant(rigel)]
    proxima = stars.Star.builder(0.122, 0.154, 3042.0, 0.0017, 4.85e9).luminosity_class("V").build()
    out += ["", "=== Proxima Centauri (approximation) ===", mk(proxima), life(proxima), "(Much longer than the age of the universe!)"]
    out += ["", "=== Auto-classification ==="]
    for t in (35000.0, 15000.0, 8000.0, 6500.0, 5772.0, 4500.0, 3000.0):
        out.append(f"{t:>8.0f} K → {classification.spectral_class_from_temperature(t)}{classification.spectral_subclass(t)}")
    out += ["", "=== Distance ==="]
    for d in (1.0, 10.0, 100.0, 1000.0):
        out.append(f"Sun at {d:>6.0f} pc: apparent mag = {luminosity.apparent_magnitude(abs_mag, d):+.2f}")
    out += ["", "=== A star that is refused ==="]
    try:
        stars.Star.builder(-1.0, 1.0, 5772.0, 1.0, 0.0).build()
    except stars.Invalid as e:
        out.append(f"invalid parameter: {e}")
    return out


def spectral_analysis():
    t, out = stars.Star.sun()[2], ["=== Solar Blackbody Spectrum ===", f"{'λ (nm)':>10} {'B(λ,T) (W/sr/m³)':>15}"]
    for nm in range(200, 1201, 100):
        out.append(f"{nm:>10} {power(spectral.planck_radiance_nm(float(nm), t), 4, 15)}")
    out += ["", f"Wien peak wavelength: {K['WIEN_B_NM'] / t:.1f} nm", "", "=== Doppler Shifts (H-alpha 656.3 nm) ==="]
    for v in (-300000.0, -100000.0, 0.0, 100000.0, 300000.0, 1e8):
        out.append(f"v = {v:>+12.0f} m/s → classical: {spectral.doppler_shift(656.3, v):>8.3f} nm, relativistic: "
                   f"{spectral.doppler_shift_relativistic(656.3, v):>8.3f} nm")
    out += ["", "=== Thermal Broadening ==="]
    for label, mass in (("(hydrogen):", K["AMU"]), ("(iron):    ", 55.845 * K["AMU"])):
        sigma = spectral.thermal_broadening(656.3e-9, t, mass)
        out.append(f"H-alpha broadening {label} σ = {power(sigma, 4)} m = {sigma * 1e12:.4f} pm")
    out += ["(Heavier atoms have narrower thermal lines)", "", "=== Line Profile Comparison (centered at 656.3 nm) ===",
            f"{'Δλ (nm)':>10} {'Gaussian':>12} {'Lorentzian':>12} {'Voigt':>12}"]
    for i in range(-10, 11):
        lam = 656.3 + float(i) * 0.005
        out.append(f"{lam - 656.3:>+10.4f} {spectral.gaussian_profile(lam, 656.3, 0.01):>12.4f} {spectral.lorentzian_profile(lam, 656.3, 0.005):>12.4f} "
                   f"{spectral.pseudo_voigt_profile(lam, 656.3, 0.01, 0.005):>12.4f}")
    return out


def nucleosynthesis_():
    n, t = nucleosynthesis, 15.7e6
    out = ["=== Nuclear Energy Generation Rates ===", "", "--- Solar Core (ρ=150 g/cm³, T=15.7 MK, X=0.34, X_CNO=0.01) ---",
           f"pp-chain:     {n.pp_chain_rate(150.0, 0.34, t):>12.4f} erg/g/s", f"CNO cycle:    {n.cno_cycle_rate(150.0, 0.34, 0.01, t):>12.4f} erg/g/s",
           f"Triple-alpha: {power(n.triple_alpha_rate(150.0, 0.64, t), 4, 12)} erg/g/s", f"Dominant: {n.dominant_process(t)}"]
    pp, cno = n.pp_chain_rate(100.0, 0.70, 25e6), n.cno_cycle_rate(100.0, 0.70, 0.01, 25e6)
    out += ["", "--- Massive Star Core (ρ=100, T=25 MK, X=0.70) ---", f"pp-chain:  {pp:>12.4f} erg/g/s", f"CNO cycle: {cno:>12.4f} erg/g/s",
            f"CNO/pp ratio: {cno / pp:.1f}×", f"Dominant: {n.dominant_process(25e6)}"]
    out += ["", "--- Helium Burning (ρ=10⁴, T=200 MK, Y=0.98) ---", f"Triple-alpha: {power(n.triple_alpha_rate(1e4, 0.98, 200e6), 4, 12)} erg/g/s",
            f"Dominant: {n.dominant_process(200e6)}"]
    out += ["", "=== pp-Chain Branch Fractions ===", f"{'T (MK)':>8} {'ppI':>8} {'ppII':>8} {'ppIII':>8}"]
    for mk in (5.0, 8.0, 10.0, 12.0, 14.0, 17.0, 20.0, 25.0):
        out.append(f"{mk:>8.0f} " + " ".join(f"{x:>8.3f}" for x in n.pp_branch_fractions(mk * 1e6)))
    out += ["", "=== pp vs CNO Crossover ===", f"{'T (MK)':>8} {'pp (erg/g/s)':>14} {'CNO (erg/g/s)':>14} {'Dominant':>10}"]
    for mk in (10.0, 13.0, 15.0, 17.0, 19.0, 22.0, 25.0, 30.0):
        t = mk * 1e6
        out.append(f"{mk:>8.0f} {power(n.pp_chain_rate(150.0, 0.70, t), 4, 14)} {power(n.cno_cycle_rate(150.0, 0.70, 0.01, t), 4, 14)} "
                   f"{n.dominant_process(t)}")
    return out


def starlight():
    out = ["=== Starlight ===", f"{'Star':>12} {'T (K)':>7} {'x':>7} {'y':>7} {'sRGB':>8} {'lm/W':>6} {'lux':>10}"]
    for name, t, lum, distance in (("Sun at 1 au", 5772.0, 1.0, 0.00000484813681109536), ("Proxima", 2992.0, 0.00155, 1.302),
                                   ("Betelgeuse", 3600.0, 126000.0, 168.0), ("Sirius A", 9940.0, 25.4, 2.637), ("Rigel", 12100.0, 120000.0, 264.0)):
        x, y = optics.blackbody_chromaticity(t)
        colour = "#" + "".join(f"{int(c * 255.0 + 0.5):02x}" for c in optics.blackbody_srgb(t))
        out.append(f"{name:>12} {t:>7.0f} {x:>7.4f} {y:>7.4f} {colour:>8} {optics.luminous_efficacy(t):>6.1f} {power(optics.illuminance(lum, t, distance), 2, 10)}")
    return out


def hydrogen_lines():
    out = ["=== Hydrogen in the atmospheres of stars, at 20 Pa ===", f"{'T (K)':>8} {'class':>6} {'ionised':>9} {'level 2':>10} {'Balmer':>10}"]
    for t in (3500.0, 4500.0, 5772.0, 7000.0, 8500.0, 9870.0, 11500.0, 15000.0, 25000.0):
        name = f"{classification.spectral_class_from_temperature(t)}{classification.spectral_subclass(t)}"
        out.append(f"{t:>8.0f} {name:>6} {thermal.hydrogen_ionization(t, 20.0):>9.4f} {power(thermal.hydrogen_excitation(t), 2, 10)} "
                   f"{power(thermal.balmer_strength(t, 20.0), 2, 10)}")
    return out


def supernova():
    out = ["=== What 0.07 solar masses of nickel-56 give off ===", f"{'day':>6} {'nickel':>9} {'cobalt':>9} {'iron':>9} {'power (L_sun)':>14}"]
    for day in (0.0, 5.0, 10.0, 20.0, 40.0, 80.0, 160.0, 320.0, 640.0):
        *masses, watts = nuclear.nickel_decay(0.07, day)
        out.append(f"{day:>6.0f} " + " ".join(f"{m:>9.5f}" for m in masses) + f" {power(watts / K['L_SUN'], 2, 14)}")
    return out


def files():
    """{path: text} of the expected outputs."""
    num.use(num.CR)
    return {f"docs/examples/{name}.expected": "\n".join(fn()) + "\n" for name, fn in
            (("star_basics", star_basics), ("spectral_analysis", spectral_analysis), ("nucleosynthesis", nucleosynthesis_), ("starlight", starlight),
             ("hydrogen_lines", hydrogen_lines), ("supernova", supernova))}
