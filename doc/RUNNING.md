# Running the pipeline

This guide explains how to compute candidate characters, test them and identify them, from the Anyon Atlas data
shipped in `data/atlas/`. It assumes a release build in `build/release` ([BUILDING.md](BUILDING.md)) and a Python
with `pyyaml` (`requirements.txt`; the examples use `.venv/bin/python`, written `python` below).

## Concepts

- A **modular datum** is a pair (S, T) of the Anyon Atlas, identified by its Atlas id (`B03-00019`). Only the
  pseudo-unitary bosonic records are used: 614 up to rank 12, 613 of them of rank 2 or more.
- The Atlas gives the central charge only mod 8. A **target** is a datum together with one central charge c on its
  ladder c₀ + 8ℤ, written `<Atlas id>@<c>`: `B03-00019@33/2`. Each target defines one **character space**.
- In a character space every candidate character vector is Z = Ξ P(a). Here Ξ is the exact fundamental matrix of
  the datum at c, and a is an integer vector of principal coordinates. The engine stores a, the map a → P, and the
  data (Λ, χ) that fix Ξ.
- A vector a is **admissible** when its characters have non-negative integral Virasoro multiplicities and a unique
  vacuum. The bootstrap lists every admissible a of the space that also glues with the known theories. Vectors
  related by an automorphism of the datum count once; the stored one is the lexicographically smallest a of the
  orbit.
- The exclusion tests then either **exclude** a listed vector, with an exact certificate, or leave it
  **consistent**. The consistent vectors are the space's **candidates**. A candidate may be **identified**: its
  characters are those of a known VOA, built exactly by the character library.
- A character vector does not determine a VOA. An identified vector carries one or more **VOAs**, and a VOA has one
  or more **constructions** (character-library specs). Whether two constructions with the same characters are one VOA
  is known only by construction, by a proven identity, or by a recorded decision, never from the characters
  ([schema8.md](schema8.md)).

## The pipeline

```
data/atlas/*.json.gz ── import-atlas.py ──> db/mtc.json ── voa-admin catalogue build ──> db/catalogue/current.db
                                                │                                                 │ (read by every
                                  create-bootstrap-data-db.py                                     │  stage below)
                                                ▼
                                      db/bootstrap_data.db   (targets and the job queue)
                                                │
    queue mode     rh-polar-char-sdp × N   ── each with voa-sdpb children ──>  results + candidate vectors
                   (polar-char-sdp: an optional, slower cross-check)
                                                │
    scan mode      mlde-extensions ──> character-exclude ──> simple-voa-identification   (per vector)
                                                │
                                  snapshot-db.py ──> db/snapshots/<time>.db
                                                │
                                  update-rcft-db.py  (exact re-verification, then the merge)
                                                ▼
                         db/rcft.db      db/candidates.db      db/archive.db
                                                │  optional
                  archive-boxes.py ──> count-admissible.py ──> set-space-counts.py   (admissible counts)
```

`scripts/run-pipeline.py` runs all of it in one work directory:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 HWLOC_COMPONENTS=-gl
python scripts/run-pipeline.py --work DIR [--targets A@C,...|@FILE] [--rank-max 12] \
    [--c-min C] [--c-max C | --c-below C] [--catalogue full|families|PATH] \
    [--workers 2] [--sdp-jobs 3] [--scan-workers 2] [--seed] [--counts] \
    [--steps import,catalogue,queue,bootstrap,scan,merge] [--bin build/release/bin]
```

| option | meaning |
|---|---|
| `--work DIR` | the work directory; everything is written under `DIR/db/` and `DIR/logs/` |
| `--targets` | only these targets: a comma-separated list `B03-00019@33/2,B02-00007@17`, or `@FILE` naming a file that holds such a list |
| `--rank-max`, `--c-min`, `--c-max`, `--c-below` | the scope: rank ≤ R; keep c > C, c ≤ C, c < C |
| `--catalogue` | `full` (default; about 2.2 hours to build), `families` (about a minute), or the path of an existing catalogue.db |
| `--workers` | number of `rh-polar-char-sdp` processes |
| `--sdp-jobs` | `voa-sdpb` children per bootstrap process (SDP windows solved in parallel) |
| `--scan-workers` | processes per scan stage (also the `--jobs` of seeding and counting) |
| `--seed` | merge the known VOAs of the catalogue first (see step 7) |
| `--counts` | count the admissible characters of every certified box after the merge (step 9) |
| `--steps` | run only some steps |
| `--bin` | where the programs are (for example an installed `PREFIX/bin`) |

The command runs each step with `DIR` as the working directory, prints a JSON summary at the end, and writes the
logs of every step to `DIR/logs/`. It runs on one machine. The summary of the merge step includes
`merge.pending_constructions` (constructions left pending, see step 8), `merge.same_characters_ok` (the check of the
VOA tables) and `counts`: vectors with a VOA, VOAs and constructions, three different numbers.

A work directory of version 1.0 holds `rcft.db` at schema 7, which version 1.1 does not merge into: migrate it once
first ("Migrating a database of version 1.0", below).

## The steps one by one

Everything below is what `run-pipeline.py` does. Run the commands from the work directory, with the programs on
`PATH`. The scripts also honour `VOA_ADMIN=/path/to/voa-admin`.

```bash
REPO=/path/to/rcft-landscape-classify
export PATH=$REPO/build/release/bin:$PATH
mkdir -p ~/rlc-run/db/catalogue && cd ~/rlc-run
```

### 1. Import the modular data

```bash
python $REPO/scripts/import-atlas.py --out db/mtc.json [--rank-max 12] [--jobs 4]
```

This step selects the pseudo-unitary bosonic records of `data/atlas/`, puts each into the canonical exact form
(`voa-admin mtc normalise`) and validates it exactly (`voa-admin mtc check`). Up to rank 12 there are 614 records
in `db/mtc.json`; it takes about 20 seconds. [atlas-fields.md](atlas-fields.md) describes the record format.

### 2. Build the catalogue of known theories

```bash
voa-admin catalogue build --version 1 --mtc db/mtc.json --specs $REPO/data/catalogue/specs.json \
    --out db/catalogue/catalogue-1.db > logs/catalogue-1.report.json
ln -sfn catalogue-1.db db/catalogue/current.db
```

The catalogue holds the exact characters (depth 40) of the known theories. These are the series families (affine
VOAs, minimal models, lattice VOAs, …), the catalogue models, the holomorphic VOAs and, with `--specs`, the further
constructions of `data/catalogue/specs.json`. The gluing test takes its partners from it, and the identification
stage takes its constructions from it.

- **Full** (with `--specs`): about 2.2 hours, and about 6 GB of memory at peak. Use this for real runs.
- **Families only** (without `--specs`): about 40 seconds, 570 theories. This is enough for trying things out and
  for small runs, but it has fewer gluing partners (so fewer exclusions) and fewer constructions (so fewer
  identifications).

Every module reads the catalogue as `db/catalogue/current.db` **relative to its working directory** (the `catalogue`
key of `src/*/defaults.yaml`). Always start the programs from the work directory, or pass `--set
catalogue=/abs/path.db`.

### 3. Create the job queue

```bash
python $REPO/scripts/create-bootstrap-data-db.py --out db/bootstrap_data.db --mtc db/mtc.json \
    [--rank-max R] [--c-min C] [--c-max C | --c-below C] [--targets A@C,...|@FILE] [--modules rh-polar-char-sdp]
```

This writes the targets and one job per target and module into `db/bootstrap_data.db`. Which targets exist is
set by `config/scope.yaml`. Every pseudo-unitary datum of rank 2–12 gets one rung c = c₀ + 8k in each of the
windows (0, 8], (8, 16] and (16, 24], except for:

- rungs with c ≤ 1, which are covered by the classifications (minimal models and the c = 1 list);
- rank 1, which is covered by the classification of holomorphic VOAs at c = 8, 16, 24.

That gives 1,768 targets in all: 542 with c ≤ 8, 1,155 with c ≤ 16, and 360 with 16 < c < 24 at rank ≤ 11. Use
`--dry-run` to see the count per rank before you write anything. Running the script again adds only targets that
are new, so you can widen a run later.

`--modules rh-polar-char-sdp,polar-char-sdp` also queues the polar-SDP search. It is an independent and much slower
search that must find the same vectors, and it is useful as a cross-check on a few targets. The budget per job round
is set by `--budget-s rh-polar-char-sdp=14400,polar-char-sdp=43200` (seconds; see "Resuming" below).

### 4. The bootstrap (queue mode)

```bash
for k in 0 1; do
  rh-polar-char-sdp --db db/bootstrap_data.db --defaults $REPO/src/rh-polar-char-sdp/defaults.yaml \
      --set jobs=3 --owner rh-$k --once > logs/rh-$k.log 2>&1 &
done
wait
```

Each worker claims the next queued job and runs the RH bootstrap of that target. The bootstrap has three parts:

1. Ξ from S, with an exact certificate;
2. a **certified box** on the principal coordinates, built from SDP windows that the `voa-sdpb` children solve
   (`jobs` of them at once);
3. the **exact selection** of every integer point of the box with non-negative integral multiplicities through
   q^30 that glues with every partner.

The worker writes the result and its vectors into the database. `voa-sdpb` must be on `PATH` (or set `--set
sdpb=/path/to/voa-sdpb`).

Worker options: `--once` (exit when the queue is empty; without it the worker polls for new jobs),
`--owner NAME` (a distinct name per worker), `--set key=value` and `--config extra.yaml` (override
`defaults.yaml`), `--checkpoints DIR` (default `db/checkpoints/`), `--max-jobs N`, `--max-rounds N` (default 20),
`--max-attempts N` (default 3), `--min-free-gb G` (pause when the checkpoint disk is nearly full; default 2).
`voa-admin db status --path db/bootstrap_data.db` shows the jobs by state.

### 5. The scan stages

```bash
for m in mlde-extensions character-exclude simple-voa-identification; do
  for k in 0 1; do
    $m --db db/bootstrap_data.db --defaults $REPO/src/$m/defaults.yaml --owner $m-$k --once > logs/$m-$k.log 2>&1 &
  done
  wait
done
```

These stages work on single vectors rather than on jobs, in this order:

- **mlde-extensions** computes Ξ P(a) to depth 30 with its Virasoro multiplicities. On a sample of each space it
  checks the result against the MLDE extension and against the S transformation. A mismatch is a bug and blocks the
  merge; it is never an exclusion.
- **character-exclude** runs the exclusion tests in order, each with an exact certificate:
  - `modularity`: the vector violates a constraint of the character space;
  - `lemma-g`;
  - `gluing`: with the catalogue partners at c + c̃ = 24, and with itself at c = 12;
  - `current-algebra`: the cheap tests of the weight-one currents;
  - `lagrangian`: with the Lagrangian algebras of the datum;
  - `second-moment`: an exact LP for the weight-one currents.

  A vector that no test excludes is **consistent**.
- **simple-voa-identification** looks for constructions with the characters of every consistent vector: catalogue
  theories and products of up to three of them (times copies of V_E8 and the c = 16 lattice VOAs), and simple-current
  extensions of products of blocks.

A result with more than 200,000 vectors (`max_result_vectors`) is **parked**: the scan stages leave it alone, and
the merge stores only the number of candidates of that space (completeness `counted`).

### 6. Snapshot

```bash
python $REPO/scripts/snapshot-db.py db/bootstrap_data.db db/snapshots/run1.db [--without-parked]
```

This makes a consistent copy of the working database for the merge. `--without-parked` leaves out the vectors of
parked results, which can be large; `run-pipeline.py` uses it when there are any.

### 7. Seeding the known VOAs (optional)

```bash
python $REPO/scripts/seed-known-voas.py --catalogue db/catalogue/current.db --mtc db/mtc.json --out-dir db/seed \
    --jobs 4 --apply -- --rcft db/rcft.db --archive db/archive.db --candidates db/candidates.db
```

This merges every catalogue theory with 0 < c ≤ 24 on an in-scope datum as an identified vector, after checking
exactly that Ξ P(a) equals its characters to depth 30. It also adds the classification spaces (c ≤ 1, and rank 1
at c = 8, 16, 24). Seeded spaces that are not classifications are `partial`. A later bootstrap of the same space
must keep every seeded vector, and turns the space into `bootstrap`.

Theories with equal characters are one vector, and the plan passes all of them on; the merge places each as in step 8
(the same VOA by construction or by a proven identity, VOAs that the record of decisions calls different, or a
pending construction). The summary counts `constructions`, not VOAs. A classification space whose datum and c carry an
entry of `data/charlib/exotic.json` is blocked unless the catalogue holds that entry; the one such entry today,
`a1a4`, is on a datum of rank 21, outside the shipped Atlas data.

### 8. Merge

```bash
python $REPO/scripts/update-rcft-db.py --snapshot db/snapshots/run1.db \
    [--rcft db/rcft.db] [--archive db/archive.db] [--candidates db/candidates.db] \
    [--catalogue db/catalogue/current.db] [--mtc db/mtc.json] [--host NAME] [--dry-run] [--no-backup] \
    [--decisions FILE] [--accept-on-occupied --reason TEXT]
```

The merge first creates the databases if they are missing and imports every datum of `db/mtc.json`. Then
`voa-admin rcft check` turns the snapshot into a **merge plan**. For the plan it verifies every result exactly
again: Ξ P(a) for every vector, the Ξ certificate, each identification rebuilt with its row map, and each exclusion
certificate. A space is merged only when its result is complete and every vector has passed all three scan stages.
The plan is then written:

- the space, the identified vectors, the VOAs, their constructions and realizations go to `rcft.db`;
- the candidate set goes to `candidates.db`;
- the excluded vectors with their certificates, the Ξ certificate and the origin of each object (table `provenance`) go
  to `archive.db`.

The writes go in this order: `rcft.db` in one transaction that stays open, then `archive.db`, then `candidates.db`,
then the commit of `rcft.db`, then the provenance and the merge log in `archive.db`. Whatever a rule of `rcft.db`
refuses is refused before the other two files are written, so a refused merge leaves all three as they were.

**Where a construction goes.** A character vector can carry several VOAs, and a VOA several constructions. The merge
places every construction of the plan by one rule, and decides nothing from the characters:

- the construction is stored already and realizes the vector: nothing changes;
- it is stored, but its VOA has another vector: the result is blocked (a VOA has exactly one character vector);
- the vector carries no VOA: a new VOA, labelled `V<c>.<n>`, with this construction;
- the vector carries VOAs, and the construction is one of them by construction (one construction form), by a proven
  identity (`data/voa/identities.json`), or by a recorded theorem or decision: a further construction of that VOA,
  with how it is known (`further_constructions` in the report);
- the record of decisions (`data/voa/same-characters.json`, or `--decisions FILE`) calls it different from every VOA
  of the vector: a new VOA, with the relation and the invariants that tell them apart;
- anything else: a **pending construction**, a row of `pending_construction` and an entry of `occupied_vectors.pending`
  in the report, with what a person needs to decide (the stored constructions, the new one, V_1 of each). It is not a
  VOA, not dropped, and not called the same VOA. A warning goes to stderr; the exit code stays 0.

`--accept-on-occupied --reason TEXT` stores the pending constructions of this merge as new VOAs on a person's word,
without a relation; `voa-admin rcft same-characters` then fails on those vectors until a relation is recorded.
The identification can match a vector with several groups of constructions; the merge stores the first and reports
the others under `other_groups` (all of them in `db/merge-reports/<ts>-other-groups.json`), neither stored nor
pending. Results of one space from several snapshots are merged as one, with every construction any of them gives
(`several_results`).

Merging is idempotent: the same snapshot merged again changes nothing (`rcft.db` stays byte-identical). Before
writing, the merge copies `rcft.db` and `archive.db` to `db/backups/` (the newest five are kept), unless
`--no-backup` is given. The report is printed and saved in `db/merge-reports/<ts>.json`; it carries the check of the
VOA tables (`same_characters`) and the three counts (`counts`), and lists in full every row the merge removed from
`rcft.db` or replaced (such as `pending_placed`, `relations_replaced`, `deleted.rows_of_deleted_vectors`; also in
`archive.db`, `merge_log.deleted`). A vector deleted with `--allow-delete` leaves its VOAs without a vector: they are
not deleted, the report names them (`deleted.voas_left_without_vector`), and the check fails on them until a person
decides. `--dry-run` shows what would happen without
writing. After every merge, the names, families and current groups of all constructions are computed again from
their specs ([voa-names.md](voa-names.md)).

### 9. Admissible counts (optional)

```bash
python $REPO/scripts/archive-boxes.py --local db/bootstrap_data.db [--host NAME] --archive db/archive.db
python $REPO/scripts/count-admissible.py run logs/admissible.jsonl --rcft db/rcft.db --archive db/archive.db \
    --mtc db/mtc.json --catalogue db/catalogue/current.db --min-rank 2 --max-rank 12 --lo 1 --hi 24 --jobs 4
python $REPO/scripts/count-admissible.py counts logs/admissible.jsonl logs/counts.json --rcft db/rcft.db
python $REPO/scripts/set-space-counts.py --rcft db/rcft.db --counts logs/counts.json [--dry-run]
```

The certified box of every RH search lives in the last checkpoint of its job. `archive-boxes.py` copies it into
`archive.db` (table `rh_box`). `count-admissible.py run` counts, for every space with a box, the integer points
whose characters have integral, non-negative Virasoro multiplicities through q^30. This count is taken before
gluing, and as vectors, not orbits. `set-space-counts.py` writes the counts into `character_space`
(`admissible_count`, `admissible_depth`, `admissible_source = 'rh-box'`). It refuses to change a stored count unless
`--replace` is given. `set-space-counts.py --rcft db/rcft.db --check` checks coverage and the invariants.

## Choosing targets

- **Specific targets**: `--targets B03-00019@33/2,B02-00007@17`. Each must be in scope: c must be the rung of the
  datum's ladder in one of the windows, and c must be greater than 1. Ids and c₀ = `c_mod8` are in `db/mtc.json` (or in
  `modular_data` of `rcft.db`). A target that is out of scope is reported, and the queue is not written.
- **Windows**: `--c-max 8` (1 < c ≤ 8), `--c-min 8 --c-max 16`, `--c-min 16 --c-below 24` (24 itself left out).
- **Ranks**: `--rank-max R`. The queue runs in increasing rank, then increasing c, so small spaces finish first.

What makes a target expensive is the number of principal coordinates (the dimension of a), and how far the box
extends. Both grow with the rank and with c. At large rank and large c a space can hold millions of admissible
points (such results are parked, see step 5).

## Parallelism and resources

- An `rh-polar-char-sdp` worker certifies its box by solving `--sdp-jobs` SDP windows at once, one `voa-sdpb` child
  each, and then runs the exact selection on one core. So a worker uses up to about `--sdp-jobs` cores, and at high
  rank several GB. Keep `--workers` × `--sdp-jobs` near the number of cores, and leave a few GB of memory per worker.
  The defaults (2 × 3) suit a 6-core machine.
- The scan stages are cheap next to the bootstrap. Two workers per stage are usually enough.
- Several work directories (on one machine or on several) can run at the same time. Merge them afterwards, as
  described in "Merging several runs" below.
- Set `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 HWLOC_COMPONENTS=-gl` for every run ([BUILDING.md](BUILDING.md)).

## Resuming

Run the same command again. `run-pipeline.py` skips each step that is already done:

- `db/mtc.json` exists, so the import is skipped;
- `db/catalogue/current.db` exists, so the catalogue step is skipped;
- the queue gains only targets that are new;
- the bootstrap workers continue from their checkpoints;
- the scan stages take only the vectors still pending;
- the merge is idempotent.

Widening the scope (more targets, another window) in the same work directory also works this way.

How jobs behave in the queue:

- **Ctrl-C / SIGTERM**: a worker that receives SIGINT or SIGTERM lets its job yield at the next safe point, keeps
  the job's place in the queue, and exits.
- **Crashes**: a worker that crashes or is killed loses its lease. The job is requeued with its checkpoint, after
  the lease time (600 s) or at once when a worker with the same `--owner` starts again. After 3 crashes
  (`--max-attempts`) the job is marked `failed`.
- **Budgets**: a job that uses up its budget (default 4 hours per round for the RH bootstrap) saves a checkpoint and
  goes to the end of the queue, so that other targets can progress. After 20 rounds (`--max-rounds`) it stops as
  `incomplete`, and it is not merged.
- **Slow vectors**: a scan stage that hits its per-vector time limit defers the vector and retries it later with
  the limit doubled.

`run-pipeline.py` stops after the bootstrap step when some job is not `done`. The message says so; run the command
again to continue.

## Merging several runs

Each work directory has its own `bootstrap_data.db`. To combine several runs into one `rcft.db`, choose one
directory for the merged databases, for example `~/rlc-all`. Give it the same `db/mtc.json` and the same
`db/catalogue/current.db` as the runs, so that every identification and gluing partner is the same. Then merge one
snapshot per run, each with its own `--host` name:

```bash
cd ~/rlc-all
python $REPO/scripts/snapshot-db.py ~/rlc-a/db/bootstrap_data.db db/snapshots/a.db
python $REPO/scripts/update-rcft-db.py --snapshot db/snapshots/a.db --host a
python $REPO/scripts/snapshot-db.py ~/rlc-b/db/bootstrap_data.db db/snapshots/b.db
python $REPO/scripts/update-rcft-db.py --snapshot db/snapshots/b.db --host b
# boxes for the counts, one host name per run (checkpoints are found next to each database)
python $REPO/scripts/archive-boxes.py --local ~/rlc-a/db/bootstrap_data.db --host a --archive db/archive.db
python $REPO/scripts/archive-boxes.py --local ~/rlc-b/db/bootstrap_data.db --host b --archive db/archive.db
```

The host name is recorded with the origin of every merged object, the exclusions and the boxes. It keeps apart the job numbers of
different working databases, which can coincide. If two runs computed the same space, their results must agree on
(Λ, χ) and on the set of consistent vectors. A disagreement is recorded as a conflict in `archive.db` and is not
merged. A vector that is in `rcft.db` but missing from a newer result counts as a deletion, and deletions are
refused unless `--allow-delete` is given.

Everything is keyed by content (sha256 of the canonical data), so the same space, vector or construction computed
anywhere gets the same key. Labels (`3.16.f.33o2`, `V33o2.1`) are given out at the merge and never reused.

If two runs identify one vector with different constructions, the merge places the second as in step 8: a further
construction of the stored VOA when it is one by construction or by a proven identity, otherwise a pending
construction (or a new VOA, if the record of decisions calls it different).

## Several VOAs on one vector: deciding, merging, choosing

Pending constructions and undecided vectors wait for a person. The tools for them, all run from the work directory
(defaults `db/rcft.db`, `db/archive.db`); each write keeps a copy in `db/backups/` first (unless `--no-backup`) and
accepts `--dry-run`:

```bash
voa-admin rcft same-characters --rcft db/rcft.db [--template 1]   # the check; --template: an entry per undecided vector
voa-admin rcft counts --rcft db/rcft.db                            # vectors with a VOA, VOAs, constructions
voa-admin rcft twice --rcft db/rcft.db                             # VOAs of one vector that are one VOA: must be none
voa-admin rcft decide --record --rcft db/rcft.db                   # what the record would add to the tables
python $REPO/scripts/update-rcft-db.py --record-decisions [--decisions FILE] [--dry-run]
python $REPO/scripts/update-rcft-db.py --merge-stored-twice [--also KEEP=MERGE ... --reason TEXT] [--dry-run]
python $REPO/scripts/update-rcft-db.py --primary VOA=KEY ... [--dry-run]
python $REPO/scripts/update-rcft-db.py --rename-voas [--dry-run]
```

- **Recording a decision.** Write the entry for the vector (start from the `--template 1` output of the check: as
  printed it decides nothing and is refused) into a copy of `data/voa/same-characters.json`: the VOAs of the vector,
  each a group of constructions by content key, and the relation between them (`different`, with evidence and a
  reference, or `unknown`). A group of several constructions says how they are one VOA (`"same": {"how": "theorem"
  or "decision", "reference": ...}`). Then `update-rcft-db.py --record-decisions --decisions FILE` (`--dry-run`
  first). It looks at every vector with several VOAs: it writes the relations and invariants the tables lack, merges
  VOAs that the record, a construction form or an identity calls one VOA, places the pending constructions it now
  decides (`pending_placed`), and restates what every construction says (`restated`). An invariant that the tables
  hold with another value is a conflict: nothing of that vector is written, and the exit code is 1. The report goes
  to `db/merge-reports/<ts>-record-decisions.json`.
- **Recording an identity.** Add it to `data/voa/identities.json` with its reference, rebuild (the file is compiled
  in: `cmake --build --preset release`), then `voa-admin rcft identities --rcft db/rcft.db --record` and
  `--record-decisions` as above.
- **VOAs that are one.** `--merge-stored-twice` merges the VOAs of one vector that are one VOA by construction or by
  a proven identity (`voa-admin rcft twice` shows the proof of each set). `--also KEEP=MERGE --reason TEXT` merges two
  VOAs (by label) that a person calls one; the reason is stored with that pair only. The VOA with the smaller id keeps
  its label, the other's constructions become its constructions and its label is retired with `replaced_by`. The
  report goes to `db/merge-reports/<ts>-stored-twice.json`.
- **The construction a VOA is shown by.** `--primary VOA=KEY` makes the construction with content key KEY (or its
  first hex digits) the primary construction of the VOA labelled VOA. Nothing else changes.
- **Names.** `--rename-voas` computes the name, TeX form, family and whole current group of every construction again
  from its spec (after a change to the naming code).

## Migrating a database of version 1.0

Version 1.0 wrote `rcft.db` at schema 7, where a row of `voa` was one construction. Version 1.1 reads schema 8 only
([schema8.md](schema8.md)): `scripts/update-rcft-db.py` refuses a schema-7 `rcft.db` and names the migration, and so
do `voa-admin rcft names`, `groups`, `counts`, `identities` and `decide --record`. `candidates.db` and `archive.db`
keep their schemas (the migration only reads `archive.db`). Migrate once, from the work directory, with nothing else
writing to the databases:

```bash
cd ~/rlc-run                                   # the work directory; the defaults are db/rcft.db and db/archive.db
unset VOA_IDENTITIES                           # 1. the migration writes only the identity table built into voa-admin
python $REPO/scripts/migrate-schema8.py        # 2. the checks before; nothing is written
python $REPO/scripts/migrate-schema8.py --rehearse db/schema8-rehearsal    # 3. everything on copies
python $REPO/scripts/migrate-schema8.py --apply                            # 4. the migration of db/rcft.db
python $REPO/scripts/update-rcft-db.py --rename-voas --dry-run             # 5. optional: nothing to rename
```

1. **`VOA_IDENTITIES` must not be set.** The migration writes the proven identities into the database, and takes only
   the table built into `voa-admin`; the script and `voa-admin rcft migrate-voas` both refuse to run with it.
2. **The checks before** must exit 0. They run `voa-admin rcft same-characters` on the schema-7 file: every vector
   with several rows must be decided, the rows grouped into VOAs by construction, by a proven identity or by the record
   of decisions, and the VOAs of a vector told apart by the record. If a vector is undecided, the report names it:
   `voa-admin rcft same-characters --rcft db/rcft.db --template 1` prints an entry for it, to be completed by a person
   and added to a copy of `data/voa/same-characters.json`; then pass that file with `--decisions FILE` to every step
   below. A row realizing no vector or several vectors is refused as well.
3. **The rehearsal** copies `rcft.db` and `archive.db` into the directory (the originals are only read; the directory
   must not hold earlier copies), migrates the copy, runs every check below on it, and migrates the schema-7 copy a
   second time, which must give the same content. Read `DIR/schema8-report.json`: `"ok": true` is wanted, and its
   steps show the numbers (VOAs, constructions, labels retired, pending constructions).
4. **The migration** first copies `rcft.db` to `db/backups/rcft-pre-schema8-<ts>.db` (with `--no-backup` the copy is a
   temporary file next to `rcft.db`, removed when every step passed and kept, and named in the report, when one
   failed). Then `voa-admin rcft migrate-voas`, one transaction; then the checks on the file itself:
   `PRAGMA quick_check` and `foreign_key_check`, `voa-admin rcft same-characters`, `names` (no name of a schema-7 row
   changes), `groups`, `twice` (nothing to merge), `counts`, `scripts/set-space-counts.py --check`, and
   `scripts/compare-schema7-8.py` against the copy ("nothing lost"); and the migration once more, which must write
   nothing. Reports: `db/merge-reports/<ts>-schema8.json` (the steps) and `<ts>-schema8-migrate.json` (the
   migration's own report). Exit 0 only when every step passed. A failure inside the migration leaves the file at
   schema 7, unchanged. A check that fails after it is not undone by the script: the report names the schema-7 copy;
   copy it back over `db/rcft.db` after removing `db/rcft.db-wal` and `db/rcft.db-shm`. A file already at schema 8
   gets the checks only.
5. **Optional:** `update-rcft-db.py --rename-voas --dry-run` should rename nothing. To place the constructions the
   migration left pending, run `update-rcft-db.py --record-decisions --dry-run`, then without `--dry-run` ("Several
   VOAs on one vector", above).

What the migration does: every row of the old `voa` becomes a construction with the same id, and `voa_realization`
becomes `realization`. The rows of a vector that are one VOA become one VOA: it keeps the id, label and reference of
its first row (the smallest id), which is its defining and primary construction, and the labels of the other rows are
retired with `replaced_by`, so they redirect. Constructions that version 1.0 kept only in `archive.db` (the seed's
"alternatives", which version 1.0 recorded as the same VOA without a reason, and rows retired as one VOA stored twice,
if any) come back as constructions of their VOA when a construction form, an identity or a recorded decision links
them to it, and as pending constructions otherwise. The identities and the relations of the record are written into
their tables. No other table changes.

`scripts/compare-schema7-8.py` also runs on its own:

```bash
python $REPO/scripts/compare-schema7-8.py --schema7 db/backups/rcft-pre-schema8-<ts>.db --schema8 db/rcft.db \
    --archive db/archive.db --out logs/compare-schema7-8.json
```

It rebuilds the schema-7 tables from the schema-8 file and compares them row by row with the schema-7 file; every
difference must be of a kind it explains (the schema version and time stamp; a `replaced_by` re-pointed to the VOA
that a row now belongs to, or taken away from a label whose construction is pending; a remark removed because a
construction now says the same). What schema 8 holds beyond schema 7 (the constructions back from `archive.db`, the
pending constructions, the labels the migration retired, relations, invariants, identities) is listed too. Exit 0
when nothing is unexplained.

A reader of `rcft.db` written for schema 7 needs two table names changed ([schema8.md](schema8.md), "Reading schema 7
and schema 8").

## Cost and time

From the authors' runs: one core per RH worker, several GB each.

| scope | targets | cost |
|---|---|---|
| the smoke test (8 small targets) | 8 | about 10 minutes on 6 cores |
| all spaces with c ≤ 16, rank ≤ 12 | 1,155 | several hundred core-hours (about 500–700) |
| 16 < c ≤ 20, rank ≤ 11 | | about 700 core-hours |
| beyond that | | point-by-point enumeration becomes infeasible for the large spaces |

Most targets finish in minutes. A few large ones dominate the total, at high rank and high c. The full catalogue
build (2.2 hours) is paid once and can be shared between work directories (`--catalogue PATH`).

## What the outputs mean

`db/rcft.db` ([db-schema.md](db-schema.md)) is the main result.

- **`modular_data`**: one row per imported datum. It has the canonical label `rank.ordT.letters` (`3.16.f`), the
  Atlas id (in `modular_data_ref.ref`), T as exact twists, Ŝ = S/S₀₀ as exact cyclotomic numbers, and the Atlas's
  further data in the `md_*` tables.
- **`character_space`**: one row per (datum, c) that has been merged, labelled `<datum label>.<c>`, with `/` written
  `o` (`3.16.f.33o2` is c = 33/2). Its `completeness` is one of:
  - `bootstrap`: the search is complete, and every candidate of the space is listed;
  - `classification`: the space comes from a classification (c ≤ 1, or rank 1);
  - `partial`: only seeded vectors, not yet bootstrapped;
  - `counted`: the search is complete but has more than 200,000 candidates, so only their number is stored.

  The space also stores its counts: `candidate_count` (the candidates, as Aut orbits), `viable_count` (in this
  pipeline the same set, because the candidates already glue with every partner) and `admissible_count` (the
  admissible characters in the certified box, as vectors, before gluing; from step 9).
- **`character_vector`**: the identified (`identified`) and classified (`classified`) vectors, with their coordinate
  vector a and the size of their Aut orbit. Open candidates are not rows. They are in `candidates.db`.
- **`voa`**, **`construction`** and **`realization`** ([schema8.md](schema8.md)): a row of `voa` is one VOA, with its
  label. Its constructions are rows of `construction`, each an exact character-library spec (`spec`,
  [charlib.md](charlib.md)) from which its characters can be rebuilt, with a name computed from it
  ([voa-names.md](voa-names.md)), a family, its whole current group, and how it is known to be that VOA (`how`). A
  VOA has exactly one character vector (`realization`, per construction with its row map), and a vector any number of
  VOAs. The view `voa_shown` shows each VOA with the name of its primary construction.
- **`vector_relation`**, **`voa_invariant`**, **`pending_construction`**: what is recorded about several VOAs of one
  vector, and the constructions that wait for a decision.
- **`db/candidates.db`**: the candidate set of every space (and its `viable` population), in compressed blocks
  ([candidate-blocks.md](candidate-blocks.md)).
- **`db/archive.db`**: the excluded vectors by test, each with its certificate, the Ξ certificates, the certified
  boxes, the origin of every merged object, the merge log and any conflicts.

The candidates that remain open are consistent with every test of this engine. They are not claimed to be VOAs.

## Inspecting the results

Install the SQLite shell (`sudo apt install sqlite3`), or use Python's `sqlite3` module. All queries below only read.

```sql
-- the spaces and their counts
SELECT r.ref AS atlas_id, s.c, s.label, s.completeness, s.candidate_count, s.admissible_count
FROM character_space s JOIN modular_data_ref r ON r.md_id = s.md_id
ORDER BY s.md_id, s.c;

-- the identified vectors of one space and their VOAs (a vector can have several)
SELECT cv.label AS vector, cv.a, v.label AS voa, v.name, v.family
FROM voa_vector x
JOIN voa_shown v ON v.id = x.voa_id
JOIN character_vector cv ON cv.id = x.vector_id
JOIN character_space s ON s.id = cv.space_id
WHERE s.label = '3.16.f.33o2'
ORDER BY cv.id, v.id;

-- one datum by its Atlas id
SELECT m.label, m.rank, m.conductor, m.c_mod8, m.h
FROM modular_data m JOIN modular_data_ref r ON r.md_id = m.id
WHERE r.ref = 'B03-00019';

-- VOAs by the family of their primary construction
SELECT family, COUNT(*) FROM voa_shown GROUP BY family ORDER BY 2 DESC;

-- the constructions of one VOA, each with how it is known to be that VOA
SELECT c.name, c.family, c.current_group, c.how, p.name AS same_as, c.reason
FROM construction c JOIN voa v ON v.id = c.voa_id LEFT JOIN construction p ON p.id = c.same_as
WHERE v.label = 'V33o2.1' ORDER BY (c.id != v.primary_construction), c.id;

-- vectors with several VOAs, VOAs with several constructions, pending constructions
SELECT cv.label, COUNT(*) FROM voa_vector x JOIN character_vector cv ON cv.id = x.vector_id
GROUP BY x.vector_id HAVING COUNT(*) > 1;
SELECT label, name, n_constructions FROM voa_shown WHERE n_constructions > 1;
SELECT cv.label, p.name FROM pending_construction p JOIN character_vector cv ON cv.id = p.vector_id;

-- the three counts
SELECT (SELECT COUNT(*) FROM character_vector WHERE status IN ('identified', 'classified')) AS vectors_with_a_voa,
       (SELECT COUNT(*) FROM voa) AS voas, (SELECT COUNT(*) FROM construction) AS constructions;
```

On the smoke test's databases, the second query lists seven VOAs for c = 33/2 on the Ising datum. Among them are
`B16,1`, `B8,1 x V_E8`, `M(4,3) x V_E8^2` and `Ex(A1,2 x A15,1; Z4)`. Each has one construction there, and the
three counts are equal (19 each); the merge report lists `M(4,3) x V_D16+`, a different VOA with the characters of
`M(4,3) x V_E8^2`, among the other groups of the identification. [schema8.md](schema8.md) has the queries for one VOA
and one vector in full.

Exclusions are in `archive.db`:

```sql
SELECT test, SUM(orbits) FROM excluded_set GROUP BY test;
```

and point by point, with certificates:

```bash
voa-admin blocks excluded --archive db/archive.db [--test second-moment] [--space-key KEY] [--certificates 1]
```

The open candidates of a space (`KEY` = `character_space.content_key`):

```bash
voa-admin blocks list --db db/candidates.db --space-key KEY            # the sets and their sizes
voa-admin blocks dump --db db/candidates.db --space-key KEY --n 100    # the coordinate vectors a
echo '[[0,1],[1,17]]' | voa-admin blocks contains --db db/candidates.db --space-key KEY   # index, or -1
```

The characters of any vector a of a space, as state counts and Virasoro multiplicities, rows in the canonical
order (vacuum, self-dual primaries, conjugate pairs):

```bash
python -c "import json, sys; r = [x for x in json.load(open('db/mtc.json'))['records'] if x['atlas_id'] == sys.argv[1]][0]; print(json.dumps(r))" B03-00019 > rec.json
echo '[[0,1],[1,1]]' > points.json
voa-admin vvmf characters --c 33/2 --points points.json --depth 10 < rec.json
```

The characters of a VOA, from its construction:

```bash
voa-admin charlib build --depth 10 "$(sqlite3 db/rcft.db "SELECT construction FROM voa_shown WHERE label = 'V33o2.1'")"
```

## Other tools

`voa-admin` has commands for single computations; run `voa-admin help` for the list. The most useful are:

- `voa-admin rh run --c C < record`: the RH bootstrap of one target, without the queue;
- `voa-admin polar run --c C < record`: the polar-SDP search of one target;
- `voa-admin vvmf fundamental|space|weight2 --c C < record`: Ξ, the character space and the weight-two forms of a
  datum;
- `voa-admin charlib build|name|kinds`: the character library;
- `voa-admin db status|snapshot|migrate`: database administration;
- `voa-admin rcft names --rcft db/rcft.db`: checks the names of the constructions;
- `voa-admin rcft groups --rcft db/rcft.db`: checks the group of every extension against its exact size;
- `voa-admin rcft same-characters|counts|twice --rcft db/rcft.db`: the check of the VOA tables, the three counts, and
  the VOAs that are one VOA;
- `voa-admin rcft identities --rcft db/rcft.db [--record]`: the proven identities of the database against the
  built-in ones.

`record` is one record of `db/mtc.json`, extracted as above.
