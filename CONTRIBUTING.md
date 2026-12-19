# Contributing

See [CLAUDE.md](CLAUDE.md) for development process and conventions.

Tara 2.0.0 is a port from Rust to Cyrius ([port plan](docs/development/tara-port-plan.md)). The Rust crate 1.1.0 is
frozen in `rust-old/` as its functional spec: it is read as text, never edited, compiled or run.

You need the Cyrius toolchain at the version pinned in `cyrius.cyml`. The reference tooling also needs Python 3
(standard library only) and MPFR (`libmpfr.so.6`), and the three-target runs need `qemu-aarch64` and `wine`. gfortran is optional: with it, the gates also
compare SSE with Hurley's Fortran. No Rust.

A change is ready when `bash scripts/gates.sh` passes. CI runs the same script.
