"""Fetches Hurley's SSE Fortran, at pinned commits and hashes, into scripts/oracle/fortran/src/ (gitignored; ADR 005).

    python3 -I -B scripts/oracle/fortran/fetch.py            # fetch what is missing, then check every file's sha256
    python3 -I -B scripts/oracle/fortran/fetch.py --check    # only check

The package (Hurley, Pols & Tout 2000, MNRAS 315, 543) is taken as AMUSE carries it. It states no licence of its own, only a
request to cite the paper, so it is never committed here. COSMIC's two files are read for what 1.1.0 took from it above 100
solar masses: no mass cap, and R_TMS extrapolated above 200.
"""
import hashlib
import sys
import urllib.request
from pathlib import Path

SRC = Path(__file__).resolve().parent / "src"
REPOS = {
    "amuse": "https://raw.githubusercontent.com/amusecode/amuse/9f8c7af041b8272417e0fce2bf17e6398a7653d8/src/amuse_sse/src/",
    "cosmic": "https://raw.githubusercontent.com/COSMIC-PopSynth/COSMIC/c79a8458f964c897689ab6f6e1b047736a471727/"
              "src/cosmic/src/"}
SHA256 = {
    "amuse/Makefile": "e4a3a4716037145aec82343bc73f96b523f9369200a56676dac5c3c0c092dc8d",
    "amuse/README_SSE": "df4c1fba97c65cdf871a8fae270096aa4e04530906827c715259faef7ba6ba65",
    "amuse/const_bse.h": "3bb7c0ca2cedb72bbc307da974e86ac852df1f9142a50d7d751a5c179a26b0c5",
    "amuse/deltat.f": "67335474ad1d01db4f31b74f72e1d32f093391a840600c14c7dfa31671bbbd05",
    "amuse/evolv1.f": "540fa5c3283a0baaab7ab1edef6ce9a9f21d826e5acd5cccadf2ba9bfa1ede33",
    "amuse/evolve.in": "a5c0268c0cad9fccc820e82f616da2ae475802d9b95c3d17a2ac5519c5ffd7cc",
    "amuse/hrdiag.f": "33de15f08a8d50a99f519483781a49b96518990d4b33793cf283985b1f3e9efc",
    "amuse/kick.f": "3c65a3dc83d341d45363e7abe368bb22fe1f59679198f4788c1935b46f22072e",
    "amuse/mlwind.f": "30822e2a37c4d4c3a4d5a84525112b30fa0ef93e7cc98938944e02b6d9e37681",
    "amuse/mrenv.f": "e9c25d0a6aea6aa17621d575beaae0e0289a3e66a66585eb32cb7051f0be79ae",
    "amuse/ran3.f": "bfedb430e8740c9621da34860b80dd21a57bdf90c7c5e8b4d7b79a78b35bdbcd",
    "amuse/sse.f": "e564cdad71c6baacd5c412130d72b271d53dcc6fbcd84558ea47f298c63d781a",
    "amuse/star.f": "82a39628c99b5590cb8d6f4a6cad253907d8882f2f2f410735a8bcf69c92b2f6",
    "amuse/zcnsts.f": "6d34a5882a37ae0c960708bf575366159375495f147d83ebba7b6d8e9aefbd32",
    "amuse/zdata.h": "ecaf0dd91908bc9f260a23ffd25ccc482d52773ec89c0ab5685f9888ec22cbfc",
    "amuse/zfuncs.f": "621124bb4ae61dca165da3399d0843b0af2afce363d3667f0f79032c6a5ffa45",
    "cosmic/star.f": "94a66256c48bc37bfc0366ce5be4c157c7ab5d4092cd3f69235a5e16eecd1fb9",
    "cosmic/zfuncs.f": "035d6a770d41db300c7d2dfa15923ad247c7e6a05a8d78c82f7b704f16481c7d",
}


def main(argv):
    bad = 0
    for rel, want in SHA256.items():
        path = SRC / rel
        if not path.exists() and argv[1:] != ["--check"]:
            repo, name = rel.split("/")
            path.parent.mkdir(parents=True, exist_ok=True)
            req = urllib.request.Request(REPOS[repo] + name, headers={"User-Agent": "generic-client"})
            path.write_bytes(urllib.request.urlopen(req, timeout=60).read())
        got = hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else "missing"
        if got != want:
            bad += 1
            print(f"  {rel}: {got}, pinned {want}")
    print(f"fetch: {len(SHA256)} files, {bad} not as pinned")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
