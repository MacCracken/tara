"""integration/soorat.rs: what soorat draws. A record is the list of its fields in order, as jsontext.py writes one, and an f32 a
Python float that is one."""
from mpfr_ref import f32

from . import sse
from .classification import format_classification
from .luminosity import absolute_bolometric_magnitude, apparent_magnitude, bolometric_correction
from .num import clamp, div, ln, max_, powf, sqrt
from .spectral import planck_radiance_nm

MASS, RADIUS, TEMPERATURE, LUMINOSITY, AGE, CLASS, SUBCLASS, LUMINOSITY_CLASS, METALLICITY = range(9)          # a Star's fields


class HrDiagramPoint:
    def from_star(star):
        return [star[TEMPERATURE], star[LUMINOSITY], format_classification(star[TEMPERATURE], star[LUMINOSITY_CLASS]),
                temperature_to_rgb(star[TEMPERATURE])]


class EvolutionTrack:
    def new(label):
        return [[], [], label]

    def push_snapshot(self, star, age_years):
        self[0].append([star[TEMPERATURE], star[LUMINOSITY], star[RADIUS]])
        self[1].append(age_years)

    def len(self):
        return len(self[1])

    def is_empty(self):
        return not self[1]

    def from_sse_ms(mass, z, label, n_points):
        track = EvolutionTrack.new(label)
        if n_points == 0 or mass <= 0.0:
            return track
        t_ms = sse.ms_lifetime(mass, z)
        for i in range(n_points):
            tau = float(i) / float(n_points - 1) if n_points > 1 else 0.0
            _, luminosity_solar, radius_solar, temperature_k = sse.ms_properties(mass, z, tau * t_ms)
            track[0].append([temperature_k, luminosity_solar, radius_solar])
            track[1].append(tau * t_ms)
        return track


class SpectralProfile:
    def from_star_blackbody(star, lambda_min_nm, lambda_max_nm, n_points, absorption_lines):
        if n_points < 2 or lambda_max_nm <= lambda_min_nm:
            return [[], [], absorption_lines]
        step = (lambda_max_nm - lambda_min_nm) / float(n_points - 1)
        wavelengths = [lambda_min_nm + float(i) * step for i in range(n_points)]
        raw = [planck_radiance_nm(lam, star[TEMPERATURE]) for lam in wavelengths]
        peak = 0.0
        for v in raw:
            peak = max_(peak, v)
        intensities = [v / peak for v in raw] if peak > 0.0 else [0.0] * n_points
        return [wavelengths, intensities, absorption_lines]


class StarField:
    def new():
        return [[]]

    def push(self, star, position, distance_pc):
        self[0].append(StarViz.from_star(star, position, distance_pc))

    def len(self):
        return len(self[0])

    def is_empty(self):
        return not self[0]


class StarViz:
    def from_star(star, position, distance_pc):
        abs_bol = absolute_bolometric_magnitude(star[LUMINOSITY])
        bc = bolometric_correction(star[TEMPERATURE])
        abs_v = abs_bol - bc
        app_mag = apparent_magnitude(abs_v, distance_pc)
        bv = temperature_to_bv(star[TEMPERATURE])
        return [position, f32(app_mag), f32(bv), f32(star[RADIUS])]


def temperature_to_rgb(temperature_k):
    # Work in hundreds of Kelvin, clamped to 2,000-40,000 K.
    t = clamp(temperature_k / 100.0, 20.0, 400.0)
    if t <= 66.0:
        r = 1.0
    else:
        x = t - 60.0
        r = clamp(329.698727446 * powf(x, -0.1332047592) / 255.0, 0.0, 1.0)
    # The clamp is on the whole `if … else …`: in a `let`, a method call after the last brace takes all of it.
    if t <= 66.0:
        x = t
        g = (99.4708025861 * ln(x) - 161.1195681661) / 255.0
    else:
        x = t - 60.0
        g = 288.1221695283 * powf(x, -0.0755148492) / 255.0
    g = clamp(g, 0.0, 1.0)
    if t >= 66.0:
        b = 1.0
    elif t <= 19.0:
        b = 0.0
    else:
        x = t - 10.0
        b = (138.5177312231 * ln(x) - 305.0447927307) / 255.0
    b = clamp(b, 0.0, 1.0)
    return [f32(r), f32(g), f32(b)]


def temperature_to_bv(temperature_k):
    if temperature_k != temperature_k or temperature_k <= 0.0:
        return 2.0
    k = temperature_k / 4600.0
    x = div(2.0 - 2.32 * k + sqrt(1.1664 * k * k + 4.0), 2.0 * k)                  # k is 0 for a subnormal temperature
    return clamp(x / 0.92, -0.4, 2.0)
