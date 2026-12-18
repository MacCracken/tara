"""SSE three ways: the accurate model, the model on glibc's rounding (1.1.0's), and Hurley's Fortran (P4, P6, class F).

    python3 -I -B scripts/oracle/sse_ref.py                  # everything below; the report goes to stdout
    python3 -I -B scripts/oracle/sse_ref.py --jobs 4         # worker processes (default: a third of the CPUs)

Measured and reported, never gated (ADR 005), except for two facts whose failure means a misreading, not rounding: every
row's stellar type agrees between the model on glibc's rounding and the Fortran (with winds, below 100 solar masses), and the
pinned rows' types are 1.1.0's. Exit 1 if either fails.

- **The pinned rows**: the 32 rows of 1.1.0's tests, against the accurate model and the Fortran.
- **Coefficients**: zpars at 7 metallicities; `star` for 210 stars and 84 helium stars.
- **The winds grid**: 1,056 rows (4 Z x 22 masses, 0.5-150, x 12 ages), each from a fresh ZAMS run.
- **The constant-mass grid**: 1,104 rows (4 Z x 23 masses, 0.5-250, x 12 ages). 1.1.0's own 966 rows are not recorded.
The ages come from each star's timescales, so every phase is met. From 100 solar masses up the Fortran is a second build
without its three 100-solar-mass rules, as COSMIC and 1.1.0 are.
"""
import math
import multiprocessing
import os
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import rustsrc as R  # noqa: E402
from model import evolv, giant, hrdiag, num, sse, track  # noqa: E402

ROOT = HERE.parents[1]
BUILD = ROOT / "build" / "sse-fortran"
UNITS = ("deltat", "evolv1", "hrdiag", "kick", "mlwind", "mrenv", "ran3", "star", "zcnsts", "zfuncs")
# What COSMIC comments out, and 1.1.0 leaves out with it: the mass caps, and `star`'s rule that a star of 100 solar masses or
# more has no nuclear timescale past helium ignition (the original stops with a FATAL ERROR there at constant mass).
CAPS = {"      if(mass0.gt.100.d0) mass = 100.d0\n": ("hrdiag", "star"),
        "      if(mt0.gt.100.d0) mt = 100.d0\n": ("hrdiag",),
        "      if(mass.ge.100.d0)then\n         tn = tscls(2)\n         goto 100\n      endif\n": ("star",)}

ZS = (0.0001, 0.001, 0.02, 0.03)
WIND_M = (0.5, 0.8, 1.0, 1.2, 1.5, 1.8, 2.0, 2.3, 2.5, 3.0, 4.0, 5.0, 6.5, 8.0, 10.0, 12.0, 15.0, 20.0, 30.0, 60.0, 100.0,
          150.0)
CONST_M = WIND_M + (250.0,)
FIELDS = ("M", "Mc", "L", "R")


# ── the Fortran ─────────────────────────────────────────────────────────────────────────────────────────────────────

def build():
    """Both binaries, from the fetched and hash-checked sources."""
    if subprocess.run([sys.executable, "-I", "-B", str(HERE / "fortran" / "fetch.py")]).returncode:
        raise SystemExit("sse_ref: the Fortran is not the pinned one")
    for variant in ("capped", "uncapped"):
        d = BUILD / variant
        d.mkdir(parents=True, exist_ok=True)
        for f in (HERE / "fortran" / "src" / "amuse").glob("*.[fh]"):
            text = f.read_text(encoding="latin-1")
            for line, units in CAPS.items():
                if variant == "uncapped" and f.stem in units:
                    if text.count(line) != 1:
                        raise SystemExit(f"sse_ref: {f.name}: a 100-solar-mass rule is not where it was")
                    text = text.replace(line, "*     (tara: removed, as in COSMIC)\n")
            (d / f.name).write_text(text, encoding="latin-1")
        r = subprocess.run(["gfortran", "-O0", "-ffp-contract=off", "-std=legacy", "-w", "-o", str(BUILD / f"sse-{variant}"),
                            str(HERE / "fortran" / "driver.f90"), *(f"{u}.f" for u in UNITS)], cwd=d, capture_output=True,
                           text=True)
        if r.returncode:
            raise SystemExit(f"sse_ref: gfortran failed\n{r.stderr}")


def fortran(requests, variant="capped"):
    """The driver's answers, one list of floats a request; None where SSE stopped itself (its FATAL ERROR)."""
    out, todo = [], list(requests)
    while todo:
        r = subprocess.run([str(BUILD / f"sse-{variant}")], input="\n".join(todo) + "\n", capture_output=True, text=True,
                           cwd=BUILD)
        got = [[float(x) for x in ln.split()] for ln in r.stdout.splitlines() if ln.strip() and "STOP" not in ln]
        out += got
        todo = todo[len(got):]
        if todo:
            out.append(None)
            todo = todo[1:]
    return out


# ── the model ───────────────────────────────────────────────────────────────────────────────────────────────────────

_models = {}


def coeffs(backend, z):
    """The metallicity's coefficients on a backend, which becomes the process's current one."""
    if _models.get("now") != backend:
        num.use(num.CR if backend == "cr" else num.libm())
        _models["now"] = backend
    if (backend, z) not in _models:
        _models[backend, z] = giant.GbCoeffs(z)
    return _models[backend, z]


def run_row(job):
    """(kw, M, Mc, L, R, steps) of one star at one age."""
    backend, z, mass, age, eta, stepped = job
    c = coeffs(backend, z)
    steps = []
    if stepped:
        s = evolv.evolve(c, 1, mass, [age], sse.SseOptions(reimers_eta=eta), steps)[0]
    else:
        s = hrdiag.evolve(c, mass, age, sse.SseOptions(reimers_eta=eta))
    return s.kw, s.mt, s.mc, s.lum, s.r, len(steps)


def star_row(job):
    backend, z, kw, mass = job
    t = track.star(coeffs(backend, z), kw, mass, mass)
    return [t.tm, t.tn, *t.tscls[1:], *t.lums[1:], *t.gb[1:]]


def grid(masses):
    """(Z, M, age in Myr): twelve ages a star, set by its constant-mass timescales."""
    rows = []
    num.use(num.CR)
    for z in ZS:
        model = sse.SseModel(z)
        for m in masses:
            ms, bgb, hei, bagb, tp, rem = model.timescales(m)[:6]
            rows += [(z, m, float(f"{a:.15e}")) for a in (
                0.3 * ms, 0.99 * ms, ms + 0.5 * (bgb - ms), bgb + 0.9 * (hei - bgb), hei + 0.1 * (bagb - hei),
                hei + 0.5 * (bagb - hei), hei + 0.9 * (bagb - hei), bagb + 0.5 * (tp - bagb), tp + 0.5 * (rem - tp),
                1.0005 * rem, 1.5 * rem, 20000.0)]
    _models.clear()
    return rows


# ── comparisons ─────────────────────────────────────────────────────────────────────────────────────────────────────

def rel(a, b):
    """The relative difference of two values; 0 when both are the same, infinity when one is zero or not finite."""
    if a == b or (a != a and b != b):
        return 0.0
    if not (math.isfinite(a) and math.isfinite(b)) or b == 0:
        return math.inf
    return abs(a - b) / abs(b)


def spread(title, rows, xs, ys):
    """One line: how many rows differ in type, and the distribution of the largest relative difference in M, Mc, L, R."""
    flips = [(r, x[0], y[0]) for r, x, y in zip(rows, xs, ys) if y is None or x[0] != y[0]]
    same = [(max(rel(a, b) for a, b in zip(x[1:5], y[1:5])), r, x[0]) for r, x, y in zip(rows, xs, ys)
            if y is not None and x[0] == y[0]]
    cuts = (0.0, 1e-15, 1e-12, 1e-9, 1e-6, 1e-3)
    tally = ", ".join(f"{'=' if c == 0 else '≤ ' + format(c, 'g')} {sum(d <= c for d, *_ in same)}" for c in cuts)
    worst = max(same, default=(0.0, None, None), key=lambda t: t[0])
    print(f"{title}: {len(rows)} rows, {len(flips)} differ in type; of the rest, largest relative difference {tally}; "
          f"worst {worst[0]:.2e} at {worst[1]}, kw {worst[2]}")
    return flips, same


def show_flips(flips, n=8):
    for r, a, b in flips[:n]:
        print(f"    Z={r[0]} M={r[1]} t={r[2]:.6f}: kw {a} against {b}")


def powers():
    """How gfortran lowers x**n, against the correctly rounded power and square-and-multiply, over 400 arguments."""
    import random
    import mpfr_ref as M
    rng = random.Random(606)
    xs = [10.0 ** rng.uniform(-2, 2.3) for _ in range(400)]
    got = fortran([f"P {x!r}" for x in xs])
    print("integer powers: of 400 arguments, how many of the Fortran's x**n differ from x^n rounded once, and from 1.1.0's "
          "square-and-multiply")
    for k, n in enumerate((2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 19, 40)):
        cr = sum(g[k] != M.powi(x, n) for g, x in zip(got, xs))
        sq = sum(g[k] != num.powidf2(x, n) for g, x in zip(got, xs))
        rust = sum(num.powidf2(x, n) != M.powi(x, n) for x in xs)
        print(f"    n = {n:2}: {cr:3} and {sq:3}; 1.1.0's differs from x^n rounded once in {rust:3}")


def main(argv):
    jobs = int(argv[argv.index("--jobs") + 1]) if "--jobs" in argv else max(1, (os.cpu_count() or 3) // 3)
    t0 = time.time()
    build()
    failed = False
    winds, const = grid(WIND_M), grid(CONST_M)
    pinned = R.pinned_sse_rows()
    pc, pw = pinned["evolve_matches_sse_reference"], pinned["evolve_with_winds_matches_sse_reference"]
    zs = (0.0001, 0.0004, 0.001, 0.004, 0.01, 0.02, 0.03)
    stars = [(z, 1, 0.1 * (2500.0 ** (k / 29.0))) for z in zs for k in range(30)]
    stars += [(z, 7, 0.32 * (200.0 ** (k / 11.0))) for z in zs for k in range(12)]

    def ask(rows, eta):
        """The Fortran at each row: the original below 100 solar masses, the uncapped build from there."""
        out = [None] * len(rows)
        for variant, pick in (("capped", lambda m: m < 100.0), ("uncapped", lambda m: m >= 100.0)):
            idx = [i for i, r in enumerate(rows) if pick(r[1])]
            for i, a in zip(idx, fortran([f"E {rows[i][0]!r} 1 {rows[i][1]!r} {rows[i][2]!r} {eta} 0.5" for i in idx], variant)):
                out[i] = a and (int(a[0]), *a[1:5], int(a[5]))
        return out

    with multiprocessing.Pool(jobs) as pool:
        def model(backend, rows, eta, stepped=None):
            return pool.map_async(run_row, [(backend, *r[:3], eta, eta > 0 if stepped is None else stepped) for r in rows],
                                  chunksize=4)
        a = {(b, n): model(b, rows, eta) for b in ("cr", "libm") for n, rows, eta in (
            ("winds", winds, 0.5), ("const", const, 0.0), ("pc", pc, 0.0), ("pw", pw, 0.5))}
        a["libm", "stepped"] = model("libm", const, 0.0, True)
        s = {b: pool.map_async(star_row, [(b, *x) for x in stars], chunksize=10) for b in ("cr", "libm")}
        f = {"winds": ask(winds, 0.5), "const": ask(const, 0.0), "pc": ask(pc, 0.0), "pw": ask(pw, 0.5)}
        a = {k: v.get() for k, v in a.items()}
        s = {k: v.get() for k, v in s.items()}

    print("\n== the pinned rows (1.1.0's tests compare at 1e-9)")
    for name, rows, first in (("constant mass", pc, 4), ("winds", pw, 4)):
        key = "pc" if rows is pc else "pw"
        for i, row in enumerate(rows):
            want = dict(zip(("Mc", "L", "R") if rows is pc else FIELDS, row[first:]))
            devs = []
            for who in (a["cr", key][i], a["libm", key][i], f[key][i]):
                if who is None:
                    devs.append("stopped")
                    continue
                got = dict(zip(FIELDS, who[1:5]))
                devs.append("type!" if who[0] != row[3] else f"{max(rel(got[k], v) for k, v in want.items()):.1e}")
            failed |= a["cr", key][i][0] != row[3]
            over = " <- past 1e-9" if devs[0] == "type!" or float(devs[0]) > 1e-9 else ""
            print(f"  {name:13} Z={row[0]:<6} M={row[1]:<5} kw {row[3]:2}: accurate model {devs[0]}, on glibc {devs[1]}, "
                  f"Fortran {devs[2]}{over}")

    print("\n== coefficients and star()")
    for b in ("cr", "libm"):
        zp = [(coeffs(b, z).zp[1:], g) for z, g in zip(zs, fortran([f"Z {z!r}" for z in zs]))]
        worst = max(rel(x, y) for mine, theirs in zp for x, y in zip(mine, theirs))
        st = fortran([f"S {z!r} {kw} {m!r} {m!r}" for z, kw, m in stars], "uncapped")
        devs = sorted(((max(rel(x, y) for x, y in zip(p, q)), j) for p, q, j in zip(s[b], st, stars)), reverse=True)
        print(f"  model ({b}) against the Fortran: zpars at {len(zs)} Z, worst {worst:.1e}; star() for {len(stars)}, "
              f"{sum(d <= 1e-13 for d, _ in devs)} within 1e-13, worst {devs[0][0]:.1e} at {devs[0][1]}")
    powers()

    print("\n== P4: correct rounding against glibc's, in the model")
    for n, rows in (("winds", winds), ("const", const)):
        flips, _ = spread(f"  {n}", rows, a["cr", n], a["libm", n])
        show_flips(flips)
        if n == "winds":
            print(f"    step counts differ in {sum(x[5] != y[5] for x, y in zip(a['cr', n], a['libm', n]))} rows")

    print("\n== class F (2): against Hurley's Fortran")
    for b in ("libm", "cr"):
        for n, rows in (("winds", winds), ("const", const)):
            flips, _ = spread(f"  {n}, model ({b})", rows, a[b, n], f[n])
            show_flips(flips)
            if n == "winds":
                low = [r for r, *_ in flips if r[1] < 100.0]
                failed |= b == "libm" and bool(low)
                print(f"    step counts differ in {sum(y is None or x[5] != y[5] for x, y in zip(a[b, n], f[n]))} rows")
    print("  The constant-mass path evaluates the age analytically, and evolv1 steps to it. The model's own integrator at eta = 0:")
    flips, same = spread("  const, stepped model (libm)", const, a["libm", "stepped"], f["const"])
    show_flips(flips)
    odd = [(d, r, kw) for d, r, kw in same if d > 1e-9]
    negative = sum(f["const"][i][4] != f["const"][i][4] for i in range(len(const)))
    print(f"    {len(odd)} rows past 1e-9: {sum(r[1] == 250.0 for _, r, _ in odd)} of them at 250 solar masses, where the "
          f"Fortran's R is NaN in {negative} (the R_TMS fit turns negative, and 1.1.0 floors it); worst of the others "
          f"{max((d for d, r, _ in odd if r[1] != 250.0), default=0.0):.1e}")
    analytic = [(d, r, kw) for d, r, kw in spread("  const, analytic model (libm) again", const, a["libm", "const"],
                                                  f["const"])[1] if d > 1e-9]
    massless = sum(kw == 15 for *_, kw in analytic)
    print(f"    {len(analytic)} analytic rows past 1e-9: {massless} massless remnants, whose core 1.1.0 reports as 0 and SSE "
          f"leaves at Mc,max; {sum(r[1] == 250.0 and kw != 15 for _, r, kw in analytic)} at 250 solar masses; the rest are "
          f"evolv1's time steps at phase ends")
    print(f"\nsse_ref: {time.time() - t0:.0f} s with {jobs} workers; " + ("FAILED" if failed else "no type disagreement"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
