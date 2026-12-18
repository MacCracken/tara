"""star.rs: Star and its builder. A Star is the list of its fields in order, as jsontext.py writes one."""
import math

import golden
import rustsrc

from .classification import spectral_class_from_temperature, spectral_subclass

T_SUN = {n: v for n, _, _, v, _ in rustsrc.consts("constants.rs")}["T_SUN"]


class Invalid(Exception):
    """TaraError::InvalidParameter: its text is the message."""


class Star:
    def new(mass_solar, radius_solar, temperature_k, luminosity_solar, age_years, spectral_class):
        return Star.builder(mass_solar, radius_solar, temperature_k, luminosity_solar, age_years
                            ).spectral_class(spectral_class).build()

    def builder(mass_solar, radius_solar, temperature_k, luminosity_solar, age_years):
        b = StarBuilder()
        b.f = [mass_solar, radius_solar, temperature_k, luminosity_solar, age_years, None, None, "V", 0.0]
        return b

    def sun():
        return Star.builder(1.0, 1.0, T_SUN, 1.0, 4.6e9).luminosity_class("V").build()


class StarBuilder:
    """`f` holds the fields in order."""

    def spectral_class(self, class_):
        self.f[5] = class_
        return self

    def spectral_subclass(self, sub):
        self.f[6] = min(sub, 9)
        return self

    def luminosity_class(self, lc):
        self.f[7] = lc
        return self

    def metallicity(self, feh):
        self.f[8] = feh
        return self

    def build(self):
        mass, radius, temperature_k, luminosity, age, class_, sub, lc, feh = self.f
        positive_finite("mass_solar", mass)
        positive_finite("radius_solar", radius)
        positive_finite("temperature_k", temperature_k)
        positive_finite("luminosity_solar", luminosity)
        if not (math.isfinite(age) and age >= 0.0):
            raise invalid("age_years", "finite and non-negative", age)
        if not math.isfinite(feh):
            raise invalid("metallicity", "finite", feh)
        class_ = spectral_class_from_temperature(temperature_k) if class_ is None else class_
        sub = spectral_subclass(temperature_k) if sub is None else sub
        return [mass, radius, temperature_k, luminosity, age, class_, sub, lc, feh]


def positive_finite(name, value):
    if not (math.isfinite(value) and value > 0.0):
        raise invalid(name, "finite and positive", value)


def invalid(name, requirement, value):
    return Invalid(f"{name} must be {requirement}, got {golden.rust_display(value)}")
