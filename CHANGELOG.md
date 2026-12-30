# Changelog

## v1.1 (2026-12-30)

A character vector does not determine a VOA. Version 1.0 stored at most one VOA per character vector and one row of
`voa` per construction; version 1.1 stores VOAs and their constructions separately, and records what is known about
several VOAs on one vector instead of deciding from the characters. Exclusions, candidate sets and the identification
of a vector are not affected.

**Database.** `rcft.db` moves from schema 7 to schema 8 ([doc/schema8.md](doc/schema8.md)). The other databases keep
their versions (`candidates.db` 2, `archive.db` 4, `bootstrap_data.db` 4, `catalogue.db` 1).

- `voa` is one row per VOA (`label`, `c`, `primary_construction`, `reference`).
- New tables: `construction` (one per character-library spec, with `name`, `name_tex`, `family`, `current_group`,
  `voa_id`, and how it is known to be its VOA: `how` ∈ `defining`, `construction`, `identity`, `theorem`, `decision`,
  with `reason` and `same_as`); `realization` (replaces `voa_realization`, keyed by construction); `identity`,
  `identity_side`, `construction_identity` (the proven identities); `vector_relation`, `vector_relation_member`
  (`different` or `unknown`, over a set of VOAs of one vector); `voa_invariant`; `pending_construction`.
- Views `voa_shown` and `voa_vector` give the shape of the schema-7 tables.
- 17 triggers: exactly one character vector per VOA; keys never change and rows are never replaced; stored and
  pending constructions are disjoint; a relation's members are VOAs of its vector; labels are never given out again.
  `retired_label.replaced_by` is a foreign key to a live VOA.
- Three counts: vectors with a VOA, VOAs, constructions (`voa-admin rcft counts`).

**Migration.** `scripts/migrate-schema8.py` migrates a version-1.0 `rcft.db` once (checks, `--rehearse DIR`,
`--apply`; it runs `voa-admin rcft migrate-voas`), and `scripts/compare-schema7-8.py` checks that nothing was lost
([doc/RUNNING.md](doc/RUNNING.md), "Migrating a database of version 1.0"). The merge refuses a schema-7 `rcft.db`.

**Merge** (`scripts/update-rcft-db.py`).

- Every construction of a plan is placed by one rule: on a vector without a VOA, a new VOA; on a vector with VOAs, a
  further construction of one of them when it is one by construction, by a proven identity or by a recorded theorem
  or decision; a new VOA when the record of decisions calls it different from every VOA there; otherwise a pending
  construction. Nothing is decided from the characters, and nothing is dropped.
- New options: `--decisions FILE`, `--accept-on-occupied --reason TEXT`, `--record-decisions`, `--primary VOA=KEY`,
  `--merge-stored-twice [--also KEEP=MERGE ... --reason TEXT]`. `--rename-voas` also sets `current_group`.
- `rcft.db` is written first and committed last, so a merge that `rcft.db` refuses leaves `archive.db` and
  `candidates.db` unchanged. Several results of one space are merged as one, with every construction they give.
- Every row removed or replaced is in the report in full and in `archive.db` (`merge_log.deleted`). New report keys:
  `occupied_vectors`, `further_constructions`, `pending_placed`, `restated`, `links_dropped`, `several_results`,
  `other_groups` (with `<ts>-other-groups.json`), `same_characters`, `counts`, `deleted.*`, `relations_replaced`,
  `invariants_replaced`, `retired_labels_repointed`, `old_seed_alternatives_ignored`. New reports
  `<ts>-stored-twice.json` and `<ts>-record-decisions.json`; backups `*-pre-twice`, `*-pre-record`, `*-pre-primary`,
  `*-pre-references`, `*-pre-rename`.
- `scripts/run-pipeline.py` reports `merge.pending_constructions`, `merge.same_characters_ok` and the three counts;
  the summary of `scripts/seed-known-voas.py` counts `constructions` instead of `voas`.

**voa-admin.**

- New: `rcft migrate-voas`, `rcft chain`, `rcft decide [--record]`, `rcft groups`, `rcft counts`,
  `rcft identities [--record]`, `rcft same-characters`; `rcft twice` reads schema 8; `charlib identities`,
  `charlib split`.
- `rcft names` checks every construction, and its `current_group`.
- `rcft seed` passes every theory of a vector on (the merge places each), and blocks a classification space whose
  datum carries an entry of `data/charlib/exotic.json` that the catalogue lacks.
- `charlib names` gives `construction_form`, `identities` and `current_group` (or `current_group_undecided` with the
  reason) and takes `--rcft DB`. `VOA_IDENTITIES=FILE` replaces the identity table for one call.
- `catalogue add-rcft` adds one theory per VOA, under its primary construction.

**Names** ([doc/voa-names.md](doc/voa-names.md)).

- `Ex(B; G)` is written exactly when the extension is a sum of simple currents of the written base, decided for
  every kind of construction by exact quantum dimensions; for a base with a block without fusion rules, by monodromy
  charges (a criterion under review). `voa-admin rcft groups` checks every group against the exact size of its
  extension.
- A part that is one `U1(N)` extended by m currents is the atom `U1(N/m²)`.
- `construction.current_group`: the whole group of a simple-current extension, which the name can show only in part.
- The canonical form applies the proven identities; the construction form does not.

**Identification.** It returns every group of matching constructions (one per canonical form) instead of one winner;
the merge stores the first group and reports the others. Up to five members of a group are tried as its
representative. A catalogue theory with the characters of an earlier one is a candidate for identification (it can
be another VOA).

**Data.**

- `data/voa/identities.json` (the proven identities, reviewed by the authors) and `data/voa/same-characters.json`
  (17 holomorphic character vectors with several VOAs, by Schellekens' list), compiled in.
- `data/charlib/exotic.json`: new entries `no374` (`(A1,1 x G2,3)^S3`, Part II, Candidate No. 374) and `a1a4`
  (`A1,1^A4` at c = 1, on a datum of rank 21 outside the shipped Atlas data, so the shipped pipeline does not reach
  it); the name of `ex412` writes its group `Z2`.

**Tests.** `ctest --preset release` runs 40 tests (30 unit, the golden test, 9 script files; new:
`unit.test_charlib_groups`, `scripts.test_exotic_a1a4`, `scripts.test_migrate_schema8`,
`scripts.test_same_characters`, `scripts.test_schema8_checks`). The end-to-end tests of the merge, the seed, the names
and the smoke test cover schema 8.

**Documentation.** New: [doc/schema8.md](doc/schema8.md). Updated: `doc/db-schema.md`, `doc/voa-names.md`,
`doc/charlib.md`, `doc/RUNNING.md`, `doc/architecture.md`, `doc/BUILDING.md`, `data/README.md`.

## v1.0 (2026-12-30)

The first public release: the RH completion and the certified polar search, the exact fundamental matrix, the MLDE
extension, the exclusion tests with certificates, the character library and the identification of candidates with
known VOAs, the job engine, and the merge into `rcft.db` (schema 7), `candidates.db` and `archive.db`.

Known issue, fixed in v1.1: `rcft.db` stored at most one VOA per character vector and one row of `voa` per
construction, so a second construction on an identified vector could be dropped or recorded as the same algebra, and
counts of "VOAs" were counts of constructions.
