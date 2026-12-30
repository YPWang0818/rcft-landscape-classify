# Database schemas

The DDL in `schema/*.sql` is the single source of truth. It is compiled into the programs: `voa-admin db init`
and the merge create databases from it, the Python scripts read it, and the tests check that every file loads in
SQLite. This file explains the roles of the databases and their conventions. The column-by-column comments are in
the SQL files.

| file | database | schema version | role |
|---|---|---|---|
| `schema/rcft.sql` | `rcft.db` | 7 | the result: modular data, character spaces, identified vectors, VOAs |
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
  | theory or VOA | its canonical character-library spec |

  The same object computed anywhere has the same key, so merges are idempotent.
- **Labels** (only in `rcft.db`) are assigned at the merge and are append-only:

  | object | label | example |
  |---|---|---|
  | modular datum | `rank.ordT.letters` | `3.16.f` |
  | character space | `<datum label>.<c slug>`, with `/` written `o` | `3.16.f.33o2` |
  | vector | `<space label>.<n>` | `3.16.f.33o2.1` |
  | VOA | `V<c slug>.<n>` | `V33o2.1` |

  A label is never an Atlas id. A label whose row leaves `rcft.db` is retired and never given out again (below).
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

**VOAs** (`voa`, `voa_realization`).

- `voa.construction` is the canonical character-library spec ([charlib.md](charlib.md)). The VOA's characters can
  be rebuilt from it.
- `name`, `name_tex` and `family` are computed from the construction ([voa-names.md](voa-names.md)), never typed
  by hand, and computed again after every merge (discriminators depend on the whole table). `name_tex` is NULL
  exactly when the name is a plain-text description. `family` is one of 13 values, enforced by a CHECK.
- `reference` is plain text (literature, Schellekens' number, and the like).
- `voa_realization` links a VOA to the vectors whose characters it has, with the `row_map` from its modules to the
  canonical primaries.
- **One VOA, one row**: a construction is stored only when it is none of the stored VOAs, by content key or by
  canonical form ([voa-names.md](voa-names.md)).

**Retired labels.**

- `retired_label` records the VOA labels whose rows left the table, with `replaced_by` (the live label that stands
  for the object now).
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
| `provenance` | per merged space, identified vector, VOA and block set: host, job, method, algorithm versions, parameter hash, code version, time |
| `merge_log` | one row per merge, with what it added, updated and deleted |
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
to version 6, and the `voa-admin blocks` commands named below.

| database | version | change |
|---|---|---|
| `rcft.db` | 2 | `character_vector.orbit_size` |
| | 3 | `counted` spaces and `candidate_count` |
| | 4 | VOA names and families computed from the construction; `name_tex` nullable; `family` checked |
| | 5 | `retired_label` |
| | 6 | admissible counts and `candidate_state` |
| | 7 | open candidates moved to `candidates.db` as blocks; retired vector labels as ranges; `label_high`, `candidate_source`, `viable_count`, `viable_count_proved` |
| `archive.db` | 2 | `rh_box` |
| | 3 | excluded vectors as block sets (`voa-admin blocks migrate-archive` converts a version-2 file) |
| | 4 | an unused table removed |
| `candidates.db` | 2 | the populations `candidates` / `viable` and `same_as` (`voa-admin blocks upgrade`) |
| `bootstrap_data.db` | 2 | `mtc.lagrangian` |
| | 3 | `vector.orbit_size` |
| | 4 | the partial indexes of the scan stages |
