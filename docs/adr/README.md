# Architecture Decision Records

Decisions about tara: what we chose, the context, and the consequences we accept.

- **Filename**: `NNN-kebab-case-title.md`, zero-padded to three digits. Never renumber.
- **One decision per ADR.** A later decision gets a new ADR, and the old one's status becomes `Superseded by NNN`.
- Accepted records are amended, never rewritten. Start from [`template.md`](template.md).

| ADR | Title | Status |
|---|---|---|
| [001](001-cyrius-port-rust-spec-accuracy-reference.md) | Port to Cyrius as 2.0.0: Rust 1.1.0 is the functional spec, accuracy is the reference | Accepted |
| [002](002-port-api-divergences.md) | The divergence register from Rust 1.1.0 | Accepted (rows appended as the port finds them) |
| [003](003-correct-rounding-and-rust-float-semantics.md) | Correct rounding, and Rust's float semantics | Accepted (P2 pending) |
| [004](004-json-byte-compatible-with-1x.md) | JSON byte-compatible with 1.x | Accepted (P3 pending) |
| [005](005-sse-references.md) | SSE's references: the model, Hurley's Fortran, trajectories and the pinned rows | Accepted (P4, P6 and the pinned commits pending) |

The plan of record is the [port plan](../development/tara-port-plan.md). Why a decision was made lives here; what is
non-obvious about the code lives in [`../architecture/`](../architecture/); how to do something lives in
[`../guides/`](../guides/).
