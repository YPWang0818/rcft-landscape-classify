# Architecture

How the programs of the engine fit together. [RUNNING.md](RUNNING.md) describes the same pipeline from the command line;
[db-schema.md](db-schema.md) describes the databases.

```
data/atlas ─import-atlas.py─> db/mtc.json ─create-bootstrap-data-db.py─> bootstrap_data.db ──┐
                                   │                                                          │
                     voa-admin catalogue build ──> catalogue.db (read-only for the modules)  │
                                                                                              ▼
   queue mode   rh-polar-char-sdp · polar-char-sdp   ── voa-sdpb children (one per SDP in flight)
   scan mode    mlde-extensions → character-exclude → simple-voa-identification
                                                                                              │
                     snapshot-db.py → update-rcft-db.py (voa-admin rcft check) ──> rcft.db, candidates.db, archive.db
```

## Components

| path | content |
|---|---|
| `lib/core` | FLINT wrappers, cyclotomic fields Q(ζ_N), exact modular data from Atlas records and their validation, the canonical order of primaries, automorphisms, content keys (sha256) |
| `lib/vvmf` | the fundamental matrix Ξ of a datum at c (lift search, solve, exact Riemann–Hilbert checks, the recursion), the Ξ certificate, character spaces Z = Ξ P(a), q-series, the weight-two forms, Aut orbits |
| `lib/sdp` | the SDP programs (crossing functionals), the certified RH windows, the polar-SDP programs, the client of `voa-sdpb` |
| `lib/lp` | HiGHS in double precision for pruning; exact rational LP verdicts with certificates |
| `lib/rh` | the RH bootstrap of one target: certified box, then exact selection |
| `lib/polar` | the polar-SDP search (depth-first search over the polar and constant coefficients) |
| `lib/mlde` | MLDE extension of character tables and the S check |
| `lib/exclude` | the exclusion tests and their certificates |
| `lib/charlib` | the exact character library ([charlib.md](charlib.md)) and the naming of VOAs ([voa-names.md](voa-names.md)) |
| `lib/catalogue` | gluing partners from `catalogue.db` and the gluing test, also as exact linear conditions on a |
| `lib/ident` | identification: catalogue products and simple-current extensions with the characters of a vector; it returns every group of matching constructions (one group per canonical form), not one winner |
| `lib/blocks` | the compressed block format of candidate sets ([candidate-blocks.md](candidate-blocks.md)) |
| `lib/engine` | SQLite access, schemas, the job queue, scan stages, checkpoints, module configuration |
| `src/<module>` | the five pipeline modules, `voa-admin`, `voa-sdpb`, `voa-sleep` (a test module of the engine) |
| `scripts/` | Python drivers: import, queue creation, snapshot, merge, seeding, counting, `run-pipeline.py` |
| `schema/` | the SQL of every database, embedded into the programs at build time |
| `data/` | data embedded at build time ([data/README.md](../data/README.md)) and the Atlas input |

The libraries are static (`build/<preset>/lib/libvoa_<name>.a`), and each program links the ones it needs. The
schemas, `data/charlib/*.json` and `data/voa/*.json` are compiled in, so the programs need no data files at run time.

## Two kinds of module

**Queue mode** (`rh-polar-char-sdp`, `polar-char-sdp`). The work items are *jobs* in the table `job` of
`bootstrap_data.db`, one per (module, target). A worker loops:

1. it releases its own stale leases (left by an earlier process with the same `--owner`) and reclaims expired
   leases;
2. it claims the queued job with the lowest `queue_pos`;
3. it runs the job with a heartbeat thread and a soft time budget;
4. it ends the job as `done`, yields it, or fails it.

The job's state moves as follows:

| event | result |
|---|---|
| claim | `lease_epoch` += 1 (a fencing token); lease of 600 s, extended by heartbeats every 30 s |
| done | the results are committed, then the state becomes `done` |
| budget used up | checkpoint saved; back to `queued` at the end of the queue, `rounds` += 1; `incomplete` after `--max-rounds` (20) |
| SIGTERM / SIGINT | checkpoint saved at the next safe point; back to `queued` at the same position; the worker exits |
| crash, OOM kill, paused process | the lease expires; the job is reclaimed at the same position, `attempts` += 1; `failed` after `--max-attempts` (3) |

Every write of a running job is *fenced*: it carries the condition `id = ? AND lease_owner = ? AND lease_epoch = ?`.
A worker whose lease was taken over can therefore change nothing; it learns this from the failed write and drops
the job.

Checkpoints are written to `<checkpoints>/<module>-<job>/e<epoch>/state.<n>.bin` (default `db/checkpoints/`). Each
write is atomic (temporary file, fsync, rename). A resumed job continues from the newest checkpoint: the RH bootstrap
between rounds of windows and inside its selection, the polar search at node boundaries. The RH checkpoint also
holds the certified box, which `scripts/archive-boxes.py` later copies into `archive.db`.

**Scan mode** (`mlde-extensions`, `character-exclude`, `simple-voa-identification`). The work items are *vectors*,
rows of the table `vector`. Each stage owns its columns `<p>_status`, `<p>_output`, `<p>_version` and `<p>_input`,
with `p` = `mlde`, `excl` or `ident`. A vector needs a stage when both hold:

- its status for that stage is `pending`, or it is `done`/`failed` but its stored input hash differs from the current
  one (the upstream output or the stage's configuration changed);
- every upstream stage is done.

Leases are per batch of vectors, fenced the same way. A vector that hits the per-item time limit is `deferred`. It is
retried with the limit doubled, once nothing else of the stage is waiting. Partial indexes (schema 4 of
`bootstrap_data.db`) let a stage find its pending items without walking the finished rows of a result. A result with
more than `max_result_vectors` (200,000) vectors is `parked`: no stage takes it, and it merges as a `counted` space.

Both kinds share the configuration layer:

1. the module's `defaults.yaml`;
2. then any `--config extra.yaml` files, deep-merged;
3. then `--set a.b=value` overrides;
4. for queue jobs, the job's own `params` last.

The resolved configuration is hashed, and the hash is stored with every result. Scalars stay exact: `33/2` and
`1e-40` are kept as strings, not converted to floats.

## The SDPB child process

SDPB keeps process-global state: one GMP/MPFR precision per process, `MPI_COMM_WORLD`, its own signal handlers, and
exceptions thrown on single ranks. The modules therefore never link it. Instead, a module talks to persistent child
processes `voa-sdpb --precision BITS` (one per precision and per parallel solve) over a pipe:

- requests and responses are newline-delimited JSON (`hello`, `solve`, `quit`);
- every number is a decimal string, printed losslessly at the process precision;
- SDPB's own console output goes to stderr, so it cannot corrupt the protocol channel;
- `voa-sdpb` runs as an MPI singleton (no `mpirun`), on one rank.

Each solve has a deadline (`window_timeout_s` / `timeout_s`). The client tells two kinds of failure apart:

- **numerical**: SDPB answers with a failure status. This follows the outcome rules of the search; a window that
  cannot be certified simply proves nothing.
- **resource death**: the child is killed by a signal (out of memory, SIGBUS), exits, or hangs past the deadline
  and is killed. This must requeue the job; it is never recorded as a mathematical outcome.

The golden tests replay recorded SDPB problems through the real `voa-sdpb` and compare the results.

## Exactness

- Every verdict on a vector is exact, or certified with interval arithmetic (FLINT/Arb), or proved by an exact dual
  vector. Double-precision LPs (HiGHS) only propose a basis or a dual vector for an exact proof, or prune and order
  an enumeration with a safety margin (the RH selection widens its LP bounds by 10⁻⁶). A point is dropped only by an
  exact test or a certified bound.
- A certified SDP window yields an integer bound only after its claim has been checked independently of SDPB:
  Arb balls computed from the exact S′, and exact Sturm counts.
- The merge does not trust the working database. `voa-admin rcft check` recomputes Ξ P(a) for every vector, checks
  the Ξ certificate, rebuilds the characters of every identifying construction with its row map, and re-checks the
  certificates before anything enters `rcft.db`.
- Equal characters never make two constructions one VOA. The merge calls them one VOA only by construction, by a
  proven identity (`data/voa/identities.json`) or by a recorded decision; otherwise a second construction on a vector
  with a VOA waits as a pending construction ([schema8.md](schema8.md)).

## Keys and idempotence

Every object has a **content key**: the sha256 of its canonical exact data.

| object | key |
|---|---|
| modular datum | sha256 of the canonical JSON |
| target / character space | sha256 of `"<datum key>@<c>"` |
| vector | from the space key and a |
| construction of a VOA | sha256 of its canonical character-library spec |

The same object computed in two work directories, or on two machines, gets the same key. Merging is therefore
idempotent, and results from several runs can be combined. Human-readable labels (`3.16.f`, `3.16.f.33o2`,
`V33o2.1`) are given out only by the merge, are append-only, and are never reused. A VOA has no content key of its
own: it is its label and its constructions.
