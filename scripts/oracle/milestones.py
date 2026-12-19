"""Which milestone carries each item of the spec (port plan §4.1, §7), and which modules have landed.

`LANDED` is the one list a module's part edits: surface_parity.py then requires the module's whole surface, and
rust_test_ledger.py its tests. SSE's split across M3-M6 follows what each function calls (rustsrc.fn_calls): `mc_fraction_tms`
calls giant.rs, so it is M4's, and `timescales` calls hrdiag.rs's remnant_formation_time, so it is M5's.
"""

# Module files whose part has landed; an SSE step as "sse:M3" … "sse:M6", and "M8" for the integration and doc tests.
LANDED = ["constants.rs", "error.rs", "logging.rs", "lib.rs", "integration/mod.rs", "star.rs", "classification.rs",
          "luminosity.rs", "atmosphere.rs", "spectral.rs", "bridge.rs", "nucleosynthesis.rs", "evolution.rs", "sse:M3", "sse:M4", "sse:M5", "sse:M6", "integration/soorat.rs", "M8"]

# What the Cyrius name of a file's public fn starts with (D4).
PREFIX = {"sse.rs": "tara_sse_", "integration/soorat.rs": "tara_soorat_"}
ORDER = ["M1", "M2", "M3", "M4", "M5", "M6", "M7", "M8"]
FILES = {
    "constants.rs": "M1", "error.rs": "M1", "logging.rs": "M1", "lib.rs": "M1", "integration/mod.rs": "M1",
    "star.rs": "M2", "classification.rs": "M2", "luminosity.rs": "M2", "atmosphere.rs": "M2", "spectral.rs": "M2",
    "nucleosynthesis.rs": "M2", "evolution.rs": "M2", "bridge.rs": "M2", "integration/soorat.rs": "M7",
    "sse/tables.rs": "M3", "sse/giant.rs": "M4", "sse/track.rs": "M4", "sse/hrdiag.rs": "M5", "sse/evolv.rs": "M6"}
# sse.rs, by name: its functions, and its types with their methods. Everything else in it is M3's.
SSE = {
    **dict.fromkeys(("mc_fraction_tms", "hg_luminosity", "hg_radius", "rgb_luminosity"), "M4"),
    **dict.fromkeys(("timescales", "evolve_with", "evolve_helium_star_with", "SsePhase", "StellarType", "WhiteDwarfCooling",
                     "NsBhMass", "WhiteDwarfMass", "SseOptions", "StellarState", "SseTimescales", "invalid_state",
                     "to_stellar_state", "valid_evolve_input", "default_reimers_eta", "default_helium_wind"), "M5"),
    **dict.fromkeys(("evolve", "evolve_helium_star", "SseModel"), "M6")}


def of(file, name=""):
    """The milestone of a spec item: `name` is a fn's, or its type's for a method."""
    return SSE.get(name, "M3") if file == "sse.rs" else FILES[file]


def landed(file, name=""):
    return f"sse:{of(file, name)}" in LANDED if file.startswith("sse") else file in LANDED


def of_test(file, test, names):
    """(milestone, due) of a Rust test: its module's, or for sse.rs the latest of what it calls; an integration or doc test
    is M8's."""
    if file == "src/sse.rs" and not test.startswith("doc "):
        steps = [SSE.get(n, "M3") for n in names]
        # `evolve_with` is the analytic path only without winds; any other options integrate.
        if any(n in names for n in ("evolve_with", "evolve_helium_star_with")) and "without_winds" not in names:
            steps.append("M6")
        ms = max(steps, default="M3")
        return ms, f"sse:{ms}" in LANDED
    if file.startswith("tests/") or test.startswith("doc "):
        return "M8", "M8" in LANDED
    ms = FILES[file.removeprefix("src/")]
    return ms, file.removeprefix("src/") in LANDED
