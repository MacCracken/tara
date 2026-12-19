"""The rows of sse/evolv.rs and of the public functions that integrate (port plan §7, M6; class T).

A trajectory is compared whole. Its row holds how many steps the run took, how often the radius control went round, a digest of
every field of every step, the fields of one of the steps, and the star at the end: one wrong bit in any step changes the digest.
The stars are sse_ref.py's winds grid, each age a run from zero age as in Hurley's evolv1, 1.1.0's sixteen pinned rows, and stars
and options drawn so that every change of type SSE makes is there. `hrdiag`, which changes the star it is given, has rows of its
own: calls sampled from such runs, and the same stars moved to a phase's edge.
"""
import itertools
import math
import multiprocessing
import os
import random

import golden as G
import mpfr_ref as M
import rustsrc as R
import sse_ref
from emit import sse_hrdiag as H
from emit.sse import INF, ZS, near, ten
from emit.sse_giant import coeffs, masses
from model import evolv, hrdiag, num, sse, track

# Private functions without rows by argument, and why.
NO_ROWS = {"deltat": "rows below", "hrdiag": "rows below", "evolve": "rows below: a trajectory each",
           "set_track": "the memo of `star`, in every trajectory", "core_exhausts_envelope": "hrdiag's answer where a core is all"}
WINDY = (0.5, 0.5, *H.CALM[2:])                                                          # SseOptions::default()
# A star for each change of type that the winds grid has not or has once or twice, from a search of 6,240 random runs:
# (Z, first type, mass, options).
RARE = [(0.008, 1, 0.9486338307640542, (1.0, 3.0, "Mestel", "Belczynski2002", "CoreMass", 3.0)),                      # 3 to 7
        (0.0001, 1, 0.7427560456884466, (0.5, 0.5, "Mestel", "Hurley2000", "CoreMass", 1.8)),                         # 5 to 11
        (0.03, 1, 20.68988650739614, (0.01, 3.0, "ModifiedMestel", "Hurley2000", "Hpe1995", 1.8)),                    # 5 to 8
        (0.02031694023746026, 1, 8.201080422712403, (0.1, 0.5, "Mestel", "Belczynski2002", "CoreMass", 1.8)),         # 6 to 13
        (0.03, 1, 112.79694981117999, (0.1, 0.0, "ModifiedMestel", "Hurley2000", "CoreMass", 3.0)),                   # 7 to 13
        (0.02, 7, 2.34855979638125, (1.0, 3.0, "Mestel", "Hurley2000", "Hpe1995", 1.3)),                              # 8 to 9, 9 to 13
        (0.03, 7, 1.1037604669378571, (3.0, 3.0, "Mestel", "Hurley2000", "CoreMass", 1.8)),                           # 9 to 11
        (0.001, 7, 1.6760113976387616, (1.0, 1.0, "Mestel", "Belczynski2002", "Hpe1995", 1.8)),                       # 9 to 12
        (0.03, 7, 1.5909550638925976, (0.1, 0.0, "ModifiedMestel", "Belczynski2002", "Hpe1995", 1.3)),                # 9 to 15
        (0.03, 7, 0.30978677352910744, (0.1, 3.0, "Mestel", "Belczynski2002", "CoreMass", 3.0)),                      # 10 at once
        (0.008, 1, 14.641500248031605, (1e-13, 3.0, "ModifiedMestel", "Hurley2000", "CoreMass", 1.3))]                # 20 times round


def digest(frames):
    """64 bits over the values of `frames` in order: for each, h = (h xor its bits) * the FNV prime, then h xor h >> 32."""
    h = 0xCBF29CE484222325
    for x in itertools.chain.from_iterable(frames):
        if x != x:
            raise ValueError("a NaN in a trajectory: its bits are no fact")
        h = ((h ^ (x if isinstance(x, int) else M.bits(x))) * 0x100000001B3) & (2 ** 64 - 1)
        h ^= h >> 32
    return h - 2 ** 64 if h >= 2 ** 63 else h


def options(rng, winds=True):
    eta = rng.choice((0.5, 0.5, 0.1, 1.0, 3.0, 1e-13)) if winds else 0.0
    return (eta, rng.choice((0.5, 0.0, 1.0, 3.0)), *rng.choice(H.OTHERS)[2:])


def runs():
    """(Z, first type, mass, age in years, options) of every trajectory."""
    rng = random.Random("evolv::evolve")
    out = [(z, 1, m, t * 1e6, WINDY) for z, m, t in sse_ref.grid(sse_ref.WIND_M)]
    out += [(z, 1, m, t * 1e6, WINDY) for z, m, t, *_ in R.pinned_sse_rows()["evolve_with_winds_matches_sse_reference"]]
    out += [(z, kw, m, 2e10, o) for z, kw, m, o in RARE]
    for _ in range(150):
        kw = rng.choice((1, 1, 7))
        out.append((rng.choice(ZS), kw, ten(rng, -1.0, 2.4) if kw == 1 else ten(rng, -0.7, 1.9), 10.0 ** rng.uniform(5.5, 10.3), options(rng)))
    return out


def _run(job):
    """One trajectory's output tokens."""
    k, (z, kw, m, age, o) = job
    steps = []
    last = evolv.evolve(coeffs(z), kw, m, [age / 1e6], sse.SseOptions(*o), steps)[0]
    at = random.Random(k).randrange(len(steps))
    return at, [G.i(len(steps)), G.i(sum(s[10] for s in steps)), G.i(digest(steps)), *(G.i(x) if isinstance(x, int) else G.f(x) for x in steps[at]),
                *H.results("StellarState", sse.to_stellar_state(last))]


def calls():
    """Calls of `hrdiag` from whole runs: (first type before, after) -> [(Z, the star before, its track's arguments, core mass, options)]."""
    rng, seen = random.Random("evolv::hrdiag"), {}
    real = evolv.hrdiag
    stars = RARE + [(rng.choice(ZS), kw, ten(rng, -0.4, 2.2) if kw == 1 else ten(rng, -0.4, 1.7), options(rng)) for kw in (1, 1, 1, 7) * 12]
    for z, kw0, m, o in stars:
        def watch(c, v, mc, opts):
            before = (z, v.kw, v.mass, v.aj, v.mt, v.trk_key, mc, o)
            out = real(c, v, mc, opts)
            kept = seen.setdefault((before[1], before[5][0], v.kw), [0, []])
            kept[0] += 1
            if len(kept[1]) < 24:
                kept[1].append(before)
            elif rng.random() < 24 / kept[0]:
                kept[1][rng.randrange(24)] = before
            return out
        evolv.hrdiag = watch
        try:
            evolv.evolve(coeffs(z), kw0, m, [2e4], sse.SseOptions(*o))
        finally:
            evolv.hrdiag = real
    sampled = [x for _, kept in seen.values() for x in kept]
    out = list(sampled)
    for z, kw, mass, aj, mt, key, mc, o in rng.sample(sampled, min(len(sampled), 260)):                  # the same star on an edge
        t = track.star(coeffs(z), *key)
        ts = t.tscls
        edges = [t.tm, ts[1], ts[2], ts[2] + ts[3], ts[13]] if kw <= 6 else [t.tm, ts[14]] if kw <= 9 else [9000.0]
        out += [(z, kw, mass, x, mt, key, mc, o) for e in edges if math.isfinite(e) and e > 0 for x in near(e)]
        if 2 <= kw <= 6:                                                    # and with the envelope all but gone, or gone
            for f in (1.0, 1.0 + 2 ** -52, 0.999, 1.02):
                if mc > 0:
                    out.append((z, kw, mass, aj, mc * f, (key[0], mass, mc * f), mc, o))
    for z, m in itertools.product(ZS, (2.5, 4.0, 6.0, 8.0, 14.0)):           # cores that no wind stops, to the end of the AGB
        c = coeffs(z)
        t = track.star(c, 1, m, m)
        end = hrdiag.agb_end(c, t, m, m)[0]
        out += [(z, kw, m, age, m, (kw, m, m), 0.5, o) for kw in (5, 6) for age in (*near(end), end * 1.001, t.tscls[13] * 0.9999)
                for o in (WINDY, H.OTHERS[5])]
    out += [(0.02, kw, m, 5.0, m, (kw, m, m), m, o) for kw in (10, 11, 12, 13, 14) for m in (*near(1.44), 0.6, 1.3, 2.5, *near(3.0))
            for o in (WINDY, H.OTHERS[1])] + on_edges()
    return list({repr(x): x for x in out}.values())


def on_edges():
    """Calls of `hrdiag` for stars that are on an edge to the bit: a mass at which a rule changes, or a core that is the star."""
    out = []

    def call(z, kw, mass, aj, mt, mc, o=WINDY, own=None):
        """Adds the call, and gives the star and the core it makes; `own` is the track's type where it is not kw."""
        key = (own or kw, mass, mt)
        out.append((z, kw, mass, aj, mt, key, mc, o))
        v = evolv.Vars()
        v.kw, v.mass, v.aj, v.mt, v.trk, v.trk_key = kw, mass, aj, mt, track.star(coeffs(z), *key), key
        return v, evolv.hrdiag(coeffs(z), v, mc, sse.SseOptions(*o))[2]

    def spent(z, m, mt):
        """An age at which a helium star's core has got to its limit, and the law of its growth still holds."""
        ts = track.star(coeffs(z), 7, m, mt).tscls
        return ts[14] + 0.25 * ((ts[5] if ts[14] > ts[6] else min(ts[4], ts[6])) - ts[14])

    for z in ZS:
        c = coeffs(z)
        hook, flash = c.zp[1] - 0.3, c.zp[2]
        call(z, 1, hook, 0.4 * track.star(c, 1, hook, hook).tm, hook, 0.0)
        for m in (flash, 1.0, 4.0):
            ts = track.star(c, 1, m, m).tscls
            for kw, age in ((3, ts[1] + 0.5 * (ts[2] - ts[1])), (4, ts[2] + 0.3 * ts[3])):
                if ts[2] > ts[1] or kw == 4:
                    core = call(z, kw, m, age, m, 0.1)[1]
                    for x in near(core):                                            # all core, or a rounding more or less
                        call(z, kw, m, age, x, 0.1)
            call(z, 3, m, ts[2] + 0.3 * ts[3], 0.8 * m, 0.3)                            # helium lights: the flash, or none
        call(z, 7, c.zp[10], 0.5 * track.star(c, 7, c.zp[10], c.zp[10]).tm, c.zp[10], 0.0)
        for m in near(1.6):
            for mt in (1.1, 1.3, 1.6):
                call(z, 8, m, spent(z, m, mt), mt, 0.5)
        end = spent(z, 4.0, 4.0)
        heaviest = call(z, 8, 4.0, end, 4.0, 1.0)[0].mt
        for most in near(heaviest):                                                 # the neutron star it leaves, against the limit
            call(z, 8, 4.0, end, 4.0, 1.0, (*WINDY[:5], most))
    for z, m in ((1e-4, 5.032286556280656), (0.008, 5.914978197621254), (0.03, 6.42716073566998)):         # a core of 1.6 at the BAGB
        ts = track.star(coeffs(z), 1, m, m).tscls
        for mt in (1.2, m):
            for x in near(m):
                call(z, 6, x, ts[12] + 0.9 * (ts[11] - ts[12]), mt if mt == 1.2 else x, 1.0)
    return out


def wind_args(rng):
    """The arguments of `mlwind`, whose parameters are all numbers."""
    out = []
    for kw in range(16):
        for lum in (*near(4000.0, 4500.0), 0.5, 100.0, 4200.0, 5e4, *near(6e5), 1e6, 3e6):
            for _ in range(2):
                mt = ten(rng, -0.7, 2.0)
                out.append((kw, lum, ten(rng, -1.0, 3.5), mt, mt * rng.random(), rng.choice(ZS), rng.choice((0.5, 0.0, 1.0)), rng.choice((0.5, 0.0, 2.0))))
        for lum in (1e3, 7e5, 2e6):                                                   # the Humphreys-Davidson limit, and little envelope
            out += [(kw, lum, r, 40.0, 10.0, 0.02, 0.5, 0.5) for r in near(1e5 / math.sqrt(lum)) + [2e5 / math.sqrt(lum)]]
            out += [(kw, lum, 50.0, 10.0, 10.0 * f, 0.004, 0.5, 0.5) for f in (0.5, 0.8, 0.9, 0.99, 1.0)]
            out += [(kw, lum, r, mt, 0.6, 0.02, 0.5, 0.5) for mt in (1.0, *near(2.5), 6.0) for r in (30.0, 200.0, 900.0)]        # the AGB's
    return out


def step_args(rng):
    """(Z, the type and masses of a track, its age, the step before) for `deltat`, on each track's own joins."""
    out = []
    for z, kw in itertools.product(ZS, range(10)):
        c = coeffs(z)
        for m in ([0.4, 0.9, 1.6, 2.4, 4.0, 11.0, 40.0] if kw >= 7 else [x for x in masses(c) if x >= 0.1][::4]):
            for f in (1.0, 0.7):
                t = track.star(c, kw, m, m * f)
                ts = t.tscls
                joins = {0: [t.tm], 1: [t.tm], 2: [ts[1]], 3: [ts[6]], 4: [ts[2]], 5: [ts[9]], 6: [ts[12]], 7: [t.tm]}.get(kw, [ts[6]])
                out += [(z, (kw, m, m * f), a, 1.0) for a in near(*joins)[:: 1 if f == 1.0 else 3] + [t.tm * rng.random()] if math.isfinite(a)]
    return out + [(0.02, (kw, 1.0, 1.0), 10.0, d) for kw in range(10, 16) for d in (0.0, 1e-5, *near(0.01, 50.0), 7.0, 1e4)]


def samples():
    """(Z, mass, last age in years, how many ages, options) of the tracks: k/n of the last age for k from 1."""
    rng = random.Random("evolv::track")
    out = [(z, m, 2e10, 40, WINDY) for z in ZS for m in (0.5, 1.0, 2.0, 5.0, 20.0, 60.0)] + [(0.02, 1.0, 1.3e10, 20, o) for o in (WINDY, H.CALM)]
    out += [(0.02, 0.07, 1e14, 7, WINDY), (0.02, 0.1, 4.5e12, 7, WINDY)]                        # the least mass that has winds
    return out + [(rng.choice(ZS), ten(rng, -1.2, 2.2), 10.0 ** rng.uniform(6.5, 10.3), rng.choice((1, 7, 40, 100)), options(rng, rng.random() < 0.7))
                  for _ in range(24)]


def _sample(job):
    z, m, end, n, o = job
    got = H.public_model("evolve_track")(m, z, [end * k / n for k in range(1, n + 1)], sse.SseOptions(*o))
    names = [p[0] for p in PHASES]
    flat = lambda s: (names.index(sse.StellarType.phase(s[0])), *s[1:5], s[0], *s[5:])
    return [G.i(len(got)), G.i(digest(map(flat, got))), *H.results("StellarState", got[-1])]


PHASES = next(e[4] for e in R.enums("sse.rs") if e[0] == "SsePhase")


def args(name, params, rng):
    """The argument tuples of a function on plain numbers."""
    if name != "mlwind":
        raise ValueError(f"{name}: no grid for {params}")
    return wind_args(rng)


def model(name):
    return getattr(evolv, name)


def rng_of(name):
    return random.Random(f"evolv::{name}")


def start():
    """Starts the long work in a few processes, for `rows` to wait for: (pool, its jobs, their results)."""
    pool = multiprocessing.Pool(max(1, min(4, (os.cpu_count() or 4) // 4)), num.use, (num.CR,))
    jobs, tracks = runs(), samples()
    sampled = pool.apply_async(calls)                                                    # the longest first
    done = pool.map_async(_run, list(enumerate(jobs)), chunksize=12)                     # the twelve ages of a star share a cache
    return pool, jobs, tracks, sampled, done, pool.map_async(_sample, tracks, chunksize=1)


def rows(m, top, started):
    """Adds the rows: to `m` those of evolv.rs, and to `top`, sse.rs's module, the tracks."""
    pool, jobs, tracks, sampled, done, ends = started
    named = lambda f: f"sse/evolv.rs::{f}"
    for z, key, age, before in step_args(rng_of("deltat")):
        t = track.star(coeffs(z), *key)
        dt, dtr = evolv.deltat(key[0], age, t.tm, t.tn, t.tscls, before)
        m.row(named("deltat"), "C", [G.f(z), *H.inputs("&Track", key), G.f(age), G.f(before)], [G.f(dt), G.f(dtr)])
    for z, kw, mass, aj, mt, key, mc, o in sampled.get():
        v = evolv.Vars()
        v.kw, v.mass, v.aj, v.mt, v.trk, v.trk_key = kw, mass, aj, mt, track.star(coeffs(z), *key), key
        r, lum, core = evolv.hrdiag(coeffs(z), v, mc, sse.SseOptions(*o))
        m.row(named("hrdiag"), "C", [G.f(z), G.i(kw), *map(G.f, (mass, aj, mt)), *H.inputs("&Track", key), G.f(mc), *H.inputs("&SseOptions", o)],
              [*map(G.f, (r, lum, core)), G.i(v.kw), *map(G.f, (v.mass, v.aj, v.mt, v.trk.tm, v.trk.tn))])
    for (z, kw, mass, age, o), (at, out) in zip(jobs, done.get(), strict=True):
        m.row(named("evolve"), "T", [G.f(z), G.i(kw), G.f(mass), G.f(age), *H.inputs("&SseOptions", o), G.i(at)], out)
    for (z, mass, end, n, o), out in zip(tracks, ends.get(), strict=True):
        top.row("sse.rs::SseModel::evolve_track", "T", [G.f(z), G.f(mass), G.f(end), G.i(n), *H.inputs("&SseOptions", o)], out)
    pool.close()
    pool.join()
