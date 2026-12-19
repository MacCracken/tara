"""The optics bridge (ADR 007): what the light of a black body looks like to the CIE 1931 standard observer.

tara's own work, so there is no Rust text: the formulas are CIE 15's (tristimulus values, and the maximum luminous efficacy of 683
lumens a watt) and IEC 61966-2-1's (sRGB). The observer is the table the bridge reads, taken as text from lib/prakash.cyr; its 243
cells were compared with the published table once (port-parity.md).
"""
import math
import re
from pathlib import Path

import mpfr_ref as M
import rustsrc

from .num import div, max_, powf, powi
from .spectral import planck_radiance_nm

globals().update({n: v for n, _, _, v, _ in rustsrc.consts("constants.rs")})
K_M = 683.0                                                  # lm/W
STEP_M = 5e-9                                                # the table's step
PC_M = 30856775814913673.0                                   # the parsec, 648000 / pi au (IAU 2015 B2)
# XYZ to linear sRGB, with D65 as its white (Lindbloom's seven digits, which are prakash's).
TO_RGB = ((3.2404542, 1.5371385, 0.4985314), (0.9692660, 1.8760108, 0.0415560), (0.0556434, 0.2040259, 1.0572252))


def observer():
    """The 81 rows of x, y and z from 380 to 780 nm, as prakash's `_cie1931` stores them."""
    text = (Path(__file__).resolve().parents[3] / "lib" / "prakash.cyr").read_text(encoding="utf-8")
    body = text[text.index("fn _cie1931() {"):]
    cells = {int(at): M.from_bits(int(word, 16)) for at, word in
             re.findall(r"store64\(t \+ (\d+), 0x([0-9A-F]{16})\)", body[:body.index("\n}")])}
    if sorted(cells) != list(range(0, 1944, 8)):
        raise ValueError("lib/prakash.cyr: _cie1931 is not 243 cells")
    return [tuple(cells[24 * i + 8 * k] for k in range(3)) for i in range(81)]


OBSERVER = observer()


def sums(temperature_k):
    """The sums of radiance times x, y and z over the table, or None where there is no light to see or too much to add up."""
    x = y = z = 0.0
    for i, (cx, cy, cz) in enumerate(OBSERVER):
        light = planck_radiance_nm(float(380 + 5 * i), temperature_k)
        x, y, z = x + light * cx, y + light * cy, z + light * cz
    return (x, y, z) if y > 0.0 and math.isfinite(x + y + z) else None


def blackbody_xyz(temperature_k):
    s = sums(temperature_k)
    return (s[0] / s[1], 1.0, s[2] / s[1]) if s else (0.0, 0.0, 0.0)


def blackbody_chromaticity(temperature_k):
    s = sums(temperature_k)
    if not s:
        return 0.0, 0.0
    whole = s[0] + s[1] + s[2]
    return s[0] / whole, s[1] / whole


def gamma(c):
    return 12.92 * c if c <= 0.0031308 else 1.055 * powf(c, 1.0 / 2.4) - 0.055


def blackbody_srgb(temperature_k):
    x, y, z = blackbody_xyz(temperature_k)
    if y == 0.0:
        return 0.0, 0.0, 0.0
    (rx, ry, rz), (gx, gy, gz), (bx, by, bz) = TO_RGB
    red = max_(rx * x - ry * y - rz * z, 0.0)
    green = max_(gy * y - gx * x + gz * z, 0.0)
    blue = max_(bx * x - by * y + bz * z, 0.0)
    top = max_(max_(red, green), blue)
    return tuple(M.f32(gamma(c / top)) for c in (red, green, blue))


def luminous_efficacy(temperature_k):
    s = sums(temperature_k)
    if not s:
        return 0.0
    return K_M * (s[1] * STEP_M) * math.pi / (SIGMA_SB * powi(temperature_k, 4))


def illuminance(luminosity_solar, temperature_k, distance_pc):
    if not distance_pc > 0.0:
        return 0.0
    d = distance_pc * PC_M
    return div(luminosity_solar * L_SUN, 4.0 * math.pi * d * d) * luminous_efficacy(temperature_k)
