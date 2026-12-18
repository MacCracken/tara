"""One emitter per golden module: each `emit()` returns a golden.Module of accurate rows (gen.py writes them).

Inputs must not depend on the host: random ones come from random.Random with a fixed seed and MPFR (`mpfr_ref.pow`), never
from Python's `**` or `math`, whose last bit is the host libm's.
"""
