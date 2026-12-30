# Database schemas

The DDL in `schema/*.sql` is the single source of truth. It is compiled into the programs: `voa-admin db init`
and the merge create databases from it, the Python scripts read it, and the tests check that every file loads in
SQLite. This file explains the roles of the databases and their conventions. The column-by-column comments are in
the SQL files.

| file | database | schema version | role |
|---|---|---|---|
| `schema/rcft.sql` | `rcft.db` | 8 | the result: modular data, character spaces, identified vectors, VOAs and their constructions |
| `schema/candidates.sql` | `candidates.db` | 2 | the open candidates of every space, in compressed blocks |
| `schema/archive.sql` | `archive.db` | 4 | excluded vectors with certificates, Ξ certificates, certified boxes, origin of every merged object, merge log, conflicts |
| `schema/bootstrap_data.sql` | `bootstrap_data.db` | 4 | the working database of one run: targets, the job queue, results, vectors and their scan-stage states |
| `schema/catalogue.sql` | `catalogue.db` | 1 | the known theories with exact characters; read-only for the modules |

`rcft.db` does not need `archive.db` to be read. `candidates.db` goes with `rcft.db`: it holds the candidate sets
that `rcft.db` counts. The schema version is the `schema_version` row of each database's `meta` table.

## Conventions (all databases)

- **No floats.** Rationals are TEXT `"p/q"` (`"0"`, `"-7/3"`). Integers are SQLite INTEGERs when they fit, and
  decimal strings inside JSON when they may not (q-series coefficients).
- **Cyclotomic numbers** are JSON `{"N": N, "c": [...]}`: the φ(N) rational coefficients in the power basis
  1, ζ_N, …, ζ_N^{φ(N)−1} of Q(ζ_N). For modular data N = ord T, and every entry of Ŝ = S/S₀₀ is reduced to
  Q(ζ_{ord T}).
- **Object indices** are canonical positions: [vacuum | self-dual primaries by h | representatives of the conjugate
  pairs by h | their conjugates, aligned]. Anyon Atlas indices appear only in `modular_data_ref.object_map` (Atlas
  index → canonical position). Every `md_*` table stores canonical positions, relabelled at import.
- **Content keys** are sha256 hex digests:

  | object | key |
  |---|---|
  | modular datum | the canonical JSON |
  | target or character space | `"<datum key>@<c>"`, with c the reduced fraction |
  | vector | the space key and a |
  | theory or construction of a VOA | its canonical character-library spec |

  The same object computed anywhere has the same key, so merges are idempotent.
- **Labels** (only in `rcft.db`) are assigned at the merge and are append-only:

  | object | label | example |
  |---|---|---|
  | modular datum | `rank.ordT.letters` | `3.16.f` |
  | character space | `<datum label>.<c slug>`, with `/` written `o` | `3.16.f.33o2` |
  | vector | `<space label>.<n>` | `3.16.f.33o2.1` |
  | VOA | `V<c slug>.<n>` | `V33o2.1` |

  A label is never an Atlas id. A VOA label names a VOA, not a construction. A label whose row leaves `rcft.db` is
  retired and never given out again (below).
- **JSON** columns hold compact JSON.

## rcft.db

**Modular data.**

- `modular_data`: rank, conductor N = ord T, c mod 8, the twists h (mod 1), Ŝ, the conjugation, and the numbers of
  self-dual primaries and of conjugate pairs.
- `modular_data_ref`: the Anyon Atlas record id and the object map. No other external reference is stored.
- The `md_*` tables hold the Atlas's further data, stored although partly computable; every computable field is
  cross-checked exactly at import, and the Atlas's floating-point fields are never stored
  ([atlas-fields.md](atlas-fields.md)): fusion rules (`md_fusion`), properties (`md_property`), the automorphism
  group (`md_symmetry`; the automorphisms as permutations unless |Aut| > 5040), invertible objects
  (`md_invertible`), prime decompositions (`md_decomposition`), condensable algebras with a Lagrangian flag
  (`md_condensable_algebra`), fusion subcategories (`md_fusion_subcategory`), realizations (`md_realization`) and
  fermionic sectors (`md_fermionic_sector`).

**Character spaces** (`character_space`).

- One row per merged (datum, c), with the data that fix the fundamental matrix: `lambda`, `chi`, `resonant`. It
  also stores `a_to_p`, the exact affine map from the coordinates a to the principal part P, and `principal`.
- `completeness` is one of:

  | value | meaning |
  |---|---|
  | `bootstrap` | the bootstrap is complete; every candidate is listed |
  | `classification` | the space comes from a classification (c ≤ 1, or rank 1) |
  | `partial` | seeded known vectors only |
  | `counted` | complete, but over 200,000 candidates: only their number is stored |

- The counts:

  | column | what it counts |
  |---|---|
  | `candidate_count` | Aut orbits of the space's candidate set in `candidates.db`. For a `counted` space without a set: the number of candidates, with `candidate_state` `exact` or `pending` |
  | `viable_count` | orbits of the `viable` population. In this pipeline it equals the candidate set, because candidates already glue with every partner of the catalogue |
  | `viable_count_proved` | the same, using only partners whose existence needs no hypothesis |
  | `admissible_count` | integer points of the certified box with integral, non-negative Virasoro multiplicities and a unique vacuum, as vectors (not orbits), before gluing |

  `admissible_count` comes with `admissible_depth` (`all`, or the q-order through which non-negativity was checked)
  and `admissible_source`. The source is `rh-box` (the certified box of the RH search) or `external` (a population
  imported from another enumeration). The three columns are NULL together.
- `candidate_source` is the source of the candidate set (`pipeline`). `label_high` is the largest n ever used in a
  vector label of the space.

**Vectors** (`character_vector`).

- Only **identified** and **classified** vectors are rows. Open candidates live in `candidates.db`.
- `a` is the representative of its orbit under Aut(datum), the lexicographically smallest member, and `orbit_size`
  is the number of distinct images. Vectors related by an automorphism are one candidate. No reduction is made
  when |Aut| > 5040.

**VOAs and their constructions** (schema 8; [schema8.md](schema8.md) is the reader's guide, with queries).

A character vector does not determine a VOA. A vector carries any number of VOAs, and a VOA has any number of
constructions and exactly one character vector. No table assumes one or two.

| table | one row is |
|---|---|
| `voa` | one VOA: `label`, `c`, `primary_construction` (the construction it is shown by), `reference` |
| `construction` | one construction of a VOA: `content_key`, `spec`, `name`, `name_tex`, `family`, `current_group`, `voa_id`, `how`, `same_as`, `reason`, `reference` |
| `realization` | a construction realizes a vector, with its `row_map` |
| `identity`, `identity_side` | a proven identity between constructions (`data/voa/identities.json`) |
| `construction_identity` | an identity that a construction with `how = 'identity'` uses |
| `vector_relation`, `vector_relation_member` | what is recorded about a set of VOAs of one vector: `different` (with evidence and reference) or `unknown` |
| `voa_invariant` | an invariant that tells VOAs apart (kind `v1`: the Lie algebra V_1 with its levels) |
| `pending_construction` | a construction on a vector with VOAs that nothing places yet |

- `construction.spec` is the canonical character-library spec ([charlib.md](charlib.md)), and `content_key` its
  sha256 (UNIQUE: a construction is stored once). The characters can be rebuilt from the spec.
- `name`, `name_tex`, `family` and `current_group` are computed from the spec ([voa-names.md](voa-names.md)), never
  typed by hand, and computed again after every write (discriminators depend on the whole table). `name_tex` is NULL
  exactly when the name is a plain-text description. `family` is one of 13 values, enforced by a CHECK.
  `current_group` is the whole group of a simple-current extension, in standard form, or NULL.
- `realization.row_map` maps the modules of the construction to the canonical primaries; it belongs to the module
  order of that construction's spec.
- A VOA shows the name, family and group of its primary construction (the view `voa_shown`; `voa_vector` gives its
  vector with the primary construction's row map). `voa.primary_construction` and `construction.same_as` are
  composite foreign keys into the VOA's own constructions, checked at commit.
- `voa.reference` is plain text about the VOA (literature, Schellekens' number, and the like);
  `construction.reference` is plain text about one construction.
- `construction.how` says how the construction is known to be its VOA, as a statement about it and the construction
  `same_as` names: `defining` (the construction the VOA was stored with: exactly one per VOA, `same_as` NULL),
  `construction` (the same construction under another spec: one construction form), `identity` (one canonical form by
  the proven identities listed in `construction_identity`), `theorem` or `decision` (a recorded theorem, or a person's
  decision; `reason` holds the citation, or who, when and why, and is set exactly for these two). Equal characters are
  never a value of `how`.
- Triggers enforce the rules a reader relies on: a VOA has exactly one character vector; pending and stored
  constructions are disjoint; a relation's members are VOAs of its vector; the keys of a VOA, a construction, a
  pending row, a relation and a retired label never change; and a VOA, a construction or a retired label is never
  replaced by `INSERT OR REPLACE`.

### The chain of a VOA

Following `same_as` from any construction of a VOA leads to its defining construction. What every construction says is
computed by one function for all tools (`voa::admin::chain`, `src/voa-admin/voas.hpp`; as a command, `voa-admin rcft
chain`), from the constructions of the VOA and the recorded links among them:

- A *link* joins two constructions and has a strength: `construction` (one construction form) is stronger than
  `identity` (one canonical form, with the smallest set of identities that suffices: the fewest ids, then the first in
  the order of the ids), which is stronger than `theorem`, which is stronger than `decision`. The naming code finds the
  first two; a theorem or a decision is a recorded link with its own text (a group of the record with `same`, a pair
  of `--also`, or the reason a row already holds).
- The chain is the tree of the strongest links, grown from the defining construction: at each step the strongest link
  from a construction of the tree to one outside it is taken (ties: the outside construction with the smallest id, then
  the inside one with the smallest id, then the link recorded first). So no construction is linked by a weaker
  statement than what is known, and the result does not depend on the order of the input.
- A construction that no link reaches is not a construction of the VOA: the tools refuse to store it, and a merge of
  two VOAs that nothing links is refused.
- A recorded link that the tree does not need, because stronger links join its two constructions, is stored in no
  row. It is never dropped silently: the tool that restates the chain reports it in full (`links_dropped`) and writes it
  to `archive.db` (`merge_log.deleted`).

`scripts/update-rcft-db.py` restates the chain whenever a VOA gets a construction, two VOAs are merged, or
`--record-decisions` runs (after an identity is recorded, a construction that was its VOA by a decision is so by the
identity); every row that changes is reported with what it said before (`restated`). When two VOAs are merged, the
one with the smaller id keeps its defining construction. `voa-admin rcft same-characters` checks every stored
statement for its pair: `same_as` is a construction of the VOA, the chain ends at the defining construction, the forms
are equal for `construction`, the listed identities suffice for `identity` (any sufficient set is accepted), and no
link is weaker than one the naming code finds between two constructions of the VOA.

### The three counts

| count | SQL |
|---|---|
| character vectors with a VOA | `SELECT COUNT(*) FROM character_vector WHERE status IN ('identified', 'classified')` |
| VOAs | `SELECT COUNT(*) FROM voa` |
| constructions | `SELECT COUNT(*) FROM construction` |

They are three different numbers. `voa-admin rcft counts --rcft db/rcft.db` prints them with the related numbers
(vectors with several VOAs, VOAs with several constructions, pending constructions, relations), and every merge report
carries them. The number of VOAs is exact when no vector is undecided and no relation is `unknown`: the members of an
`unknown` relation are counted as separate VOAs, so with `vectors_with_an_unknown_relation` > 0 it is an upper bound.
A pending construction is not a VOA and is in none of the counts.

**Checks** (all read-only, exit 1 on a failure): `voa-admin rcft same-characters --rcft db/rcft.db` (the rules of
schema 8; also a vector with a pair of VOAs that no relation covers), `rcft names` (names, TeX forms, families and
groups are the naming code's; [voa-names.md](voa-names.md)), `rcft groups` (the group of every extension against its
exact size), `rcft twice` (VOAs of one vector that are one VOA by construction or identity: must list none), and
`PRAGMA foreign_key_check`.

**Retired labels.**

- `retired_label` records the VOA labels whose rows left `voa`: since schema 8, a VOA merged into another because
  the two are one VOA. `replaced_by` is a foreign key to `voa(label)`, so it always names a live VOA (when that VOA
  is merged into another later, the label is re-pointed), and the construction with the row's `content_key` is a
  construction of that VOA. `replaced_by` is NULL when nothing records which VOA that construction is (it is
  pending); the tool that later places it sets `replaced_by` again (`retired_labels_repointed` in its report).
- Triggers refuse retiring a live label and giving a retired label out again.
- `retired_range` (with `retired_reason`) records vector labels `<space>.<first>` … `<space>.<last>` given out and
  gone, as ranges.
- New labels are numbered after the largest label ever given, live or retired.

## candidates.db

- `cand_set`: one per (space content key, population). The population is `candidates` (every candidate of the
  space, one per Aut orbit) or `viable`. A set with `same_as = 'candidates'` has no blocks of its own: it is the
  candidate set. Every viable set this pipeline writes is such an alias.
- Each set records `source` (`pipeline` for sets written by the merge), the number of coordinates `d`, `orbits`,
  `one_by_one` (the orbits' members counted one by one), the codec, and the sha256 of its blocks.
- `cand_block` holds the points of a set as compressed blocks ([candidate-blocks.md](candidate-blocks.md)).
- An open candidate has no label. It is addressed by (space, population, index in the set).

## archive.db

| table | content |
|---|---|
| `excluded_set`, `excluded_block` | the excluded vectors as block sets, one per (space, test, job). Each block carries the certificate of every point (one JSON line per point, compressed with the set's codec). The test is `modularity`, `lemma-g`, `gluing`, `current-algebra`, `lagrangian` or `second-moment` |
| `reason` | reason texts, stored once |
| `xi_certificate` | per space, the evidence that Ξ transforms with the datum's S (a ball-arithmetic residual bound with its tail bound) |
| `rh_box` | per (space, host), the certified box of the RH search as `[[row, t, lo, hi], ...]`. With the datum and c, it regenerates the space's vector list exactly (`voa-admin rh run --box`), and it feeds the admissible counts |
| `provenance` | per merged space, identified vector, construction and block set: host, job, method, algorithm versions, parameter hash, code version, time |
| `merge_log` | one row per merge, and per run of `--record-decisions` or `--merge-stored-twice` that changes something, with what it added, updated and deleted; `deleted` holds every row it removed from `rcft.db` or replaced, in full |
| `conflict` | results for one space from different runs that disagree; they are never merged |

A certificate member larger than 1,024 bytes is stored as `{"omitted": true, "bytes", "sha256", "items"}`. The full
member stays in the working database (`vector.excl_output`) and can be recomputed from (space, a, algorithm version).

## bootstrap_data.db

The working database of one run, in WAL mode. It holds only what the modules exchange: numerics and timings go to
the logs.

- `meta`.
- `mtc`: the modular data of the run, from `db/mtc.json`, with fusion rules, automorphisms and the certain Lagrangian
  algebras.
- `target`: one per (datum, c), with a priority.
- `job`: the queue of the queue-mode modules ([architecture.md](architecture.md)). Columns: `state` (`queued`,
  `running`, `done`, `failed`, `incomplete`), `queue_pos`, `rounds`, `attempts`, `budget_s`, the lease (`lease_owner`,
  `lease_epoch`, `lease_until`), `checkpoint`, timestamps, and `error`.
- `result`: one per finished bootstrap of a target, unique per (target, method, algorithm version). It records
  whether the result is `complete`, the space data, the vanishing constraints, and the parameter hash.
- `vector`: one per candidate (orbit representative, with `orbit_size`). It has one column group per scan stage
  (status, output, version, input hash), a `verdict` (`pending`, `consistent` or `excluded`), `flags`, and a lease.
- A stage status is one of:

  | status | meaning |
  |---|---|
  | `pending` | not done yet |
  | `done` | done |
  | `deferred` | hit the per-item time limit; retried later with the limit doubled |
  | `failed` | a bug (for example Ξ P disagrees with the MLDE); blocks the merge |
  | `parked` | the result is over the vector limit; no stage takes it |

Every write of a leased row is fenced on owner and epoch. `voa-admin db status --path FILE` summarises the database,
and `scripts/snapshot-db.py` makes a consistent copy for the merge.

## catalogue.db

The known theories, written once by `voa-admin catalogue build` and then opened read-only (rollback-journal mode,
under a versioned file name, `catalogue-<N>.db`).

- `theory`: name, TeX name, c, family, the canonical spec, the number of modules and the depth, and its `source`
  (`native`: built by the character library). It also records `same_characters_as`, an earlier theory with identical
  c and characters, which need not be the same VOA (V_E8^2 and V_D16+).
- `module_character`: the exact characters (`depth` coefficients, 40 by default) of every module, with its true
  conformal weight.
- `modular_datum`: the normalised modular data that the theories realise, for partner lookup.
- `md_content_key` and `row_map` of a theory are set when its modular data is an in-scope Atlas datum.

## Schema versions

New databases are always created at the versions above, and the merge refuses an `rcft.db` or `archive.db` at any
other version. The version numbers record the history of each schema. The table is for reference; the code keeps
some converters for older files: `voa-admin db migrate --path FILE` for `bootstrap_data.db` and for `rcft.db` up
to version 6, the `voa-admin blocks` commands named below, and `scripts/migrate-schema8.py` for `rcft.db` 7 → 8
(it runs `voa-admin rcft migrate-voas` and reads `archive.db`; [RUNNING.md](RUNNING.md), "Migrating a database of
version 1.0"). Version 1.0 of this repository wrote `rcft.db` at schema 7, version 1.1 at schema 8.

| database | version | change |
|---|---|---|
| `rcft.db` | 2 | `character_vector.orbit_size` |
| | 3 | `counted` spaces and `candidate_count` |
| | 4 | VOA names and families computed from the construction; `name_tex` nullable; `family` checked |
| | 5 | `retired_label` |
| | 6 | admissible counts and `candidate_state` |
| | 7 | open candidates moved to `candidates.db` as blocks; retired vector labels as ranges; `label_high`, `candidate_source`, `viable_count`, `viable_count_proved` |
| | 8 | a row of `voa` is one VOA; `construction` (with `how`, `same_as`, `reason`, `current_group`), `realization` (was `voa_realization`), `identity`, `identity_side`, `construction_identity`, `vector_relation`, `vector_relation_member`, `voa_invariant`, `pending_construction`; `retired_label.replaced_by` a foreign key; the views `voa_shown` and `voa_vector`; triggers ([schema8.md](schema8.md)) |
| `archive.db` | 2 | `rh_box` |
| | 3 | excluded vectors as block sets (`voa-admin blocks migrate-archive` converts a version-2 file) |
| | 4 | an unused table removed |
| `candidates.db` | 2 | the populations `candidates` / `viable` and `same_as` (`voa-admin blocks upgrade`) |
| `bootstrap_data.db` | 2 | `mtc.lagrangian` |
| | 3 | `vector.orbit_size` |
| | 4 | the partial indexes of the scan stages |
