# rcft.db schema 8: VOAs and their constructions

Version 1.1 changes how `rcft.db` stores vertex operator algebras: schema 7 (version 1.0) becomes schema 8. This page
explains why, what the tables mean, how the tools fill them, and how to query them. The DDL, with a comment on every
column, is `schema/rcft.sql`. The conventions of all databases are in [db-schema.md](db-schema.md), and how a
construction is named and when two constructions are known to be one VOA are in [voa-names.md](voa-names.md). A
database written by version 1.0 is migrated once ([RUNNING.md](RUNNING.md), "Migrating a database of version 1.0").

Only the VOA tables change. Every other table of `rcft.db` (`modular_data`, `md_*`, `character_space`,
`character_vector`, `retired_range`, `retired_reason`, `meta` apart from two values) is the same, row by row, and
`candidates.db` and `archive.db` keep their schemas.

## Why: a character vector does not determine a VOA

The pipeline identifies a candidate character vector with a construction whose modules have exactly its characters.
Equal characters do not make equal VOAs:

- **A vector can carry several VOAs.** V_E8^2 and V_D16+ have the same character; at c = 24 up to seven holomorphic
  VOAs of Schellekens' list share one; and on the smoke test's B03-00019 at c = 33/2 the vector a = [1,1] is the
  character vector of both `M(4,3) x V_E8^2` and `M(4,3) x V_D16+`. These are different VOAs: their Lie algebras V_1
  differ.
- **A VOA can have several constructions.** One construction can be written as two specs (a catalogue model and the
  same simple-current extension written block by block), and two different constructions can be one VOA by a theorem
  (the identities of Part II, Appendix B).

In schema 7 a row of `voa` was one construction spec, and `voa_realization` joined rows to vectors. The database could
not say whether two rows on one vector were one VOA under two constructions, two different VOAs, or not known. The
merge decided from the characters instead: a second construction that arrived on a vector that already had a VOA was
dropped or recorded as the same VOA, and the number of rows of `voa` counted constructions, not VOAs.

Schema 8 stores what is known, and nothing else:

1. a VOA with any number of constructions, and for each construction how it is known to be that VOA;
2. a vector with any number of VOAs, and what is recorded about the VOAs of a vector: *different* (with the evidence
   and a reference) or *unknown*. When nothing is recorded the vector is *undecided*: a state that the checks report,
   never a stored value;
3. a construction that arrived on a vector with VOAs and that nothing places yet: it is kept, not dropped, and not
   counted as a VOA;
4. the proven identities between constructions, so that the database is self-contained.

Equal characters are never a reason. No table, column or check assumes one VOA per vector or one or two
constructions per VOA.

## The tables

| table | one row is | columns |
|---|---|---|
| `voa` | one VOA | `id`, `label`, `c`, `primary_construction`, `reference` |
| `construction` | one construction (one character-library spec) | `id`, `content_key`, `spec`, `name`, `name_tex`, `family`, `current_group`, `voa_id`, `how`, `reason`, `reference`, `same_as` |
| `realization` | a construction realizes a vector | `construction_id`, `vector_id`, `row_map` |
| `identity` | a proven identity between constructions | `id`, `kind`, `statement`, `basis`, `reference`, `reviewed`, `note`, `body` |
| `identity_side` | one side of an identity of kind `list` | `identity_id`, `n`, `spec`, `name` |
| `construction_identity` | an identity that a construction with `how = 'identity'` uses | `construction_id`, `identity_id` |
| `vector_relation` | what is recorded about a set of VOAs of one vector | `id`, `vector_id`, `status`, `evidence_kind`, `evidence`, `reference`, `decided_by`, `decided_at` |
| `vector_relation_member` | a VOA of that set | `relation_id`, `voa_id` |
| `voa_invariant` | an invariant that tells VOAs apart | `voa_id`, `kind`, `value`, `source` |
| `pending_construction` | a construction on a vector with VOAs that nothing places | `content_key`, `vector_id`, `spec`, `name`, `name_tex`, `family`, `row_map`, `first_seen`, `source` |
| `retired_label` | a VOA label that no longer names a VOA row | `label`, `kind`, `replaced_by`, `content_key`, `reason`, `retired_at` |

Gone from schema 7: the table `voa_realization` (now `realization`, keyed by construction) and the columns
`content_key`, `name`, `name_tex`, `family` and `construction` of `voa` (now columns of `construction`; the spec is
`construction.spec`).

**`voa`.** `label` (`V<c slug>.<n>`) names the VOA, not a construction. Labels are append-only and never reused.
`primary_construction` is the construction whose name, TeX form, family and group the VOA shows; it is one of the
VOA's own constructions (a composite foreign key, checked at commit) and can be changed with one UPDATE
(`scripts/update-rcft-db.py --primary VOA=KEY`). `reference` is plain text about the VOA itself.

**`construction`.** `content_key` is the sha256 of the canonical spec, and is UNIQUE: a construction is stored once
and belongs to one VOA. `name`, `name_tex` and `family` are computed from the spec ([voa-names.md](voa-names.md)).
`name_tex` is NULL for a construction described in plain text. Two constructions of one VOA can have the same name
(the same construction under two specs); constructions of different VOAs of one character space never do.

**`construction.how` and `construction.same_as`** say how the construction is known to be its VOA. This is a statement
about two constructions: this one, and the construction of the same VOA that `same_as` names.

| `how` | meaning | also stored |
|---|---|---|
| `defining` | the construction the VOA was stored with; exactly one per VOA | nothing; `same_as` is NULL for this construction and for no other |
| `construction` | equal to `same_as` by construction: the same construction under another spec (one construction form) | nothing |
| `identity` | equal to `same_as` by proven identities (one canonical form) | rows of `construction_identity`: a set of identities that suffices |
| `theorem` | a cited theorem says that it and `same_as` are one VOA | `reason`: the citation |
| `decision` | a person decided that it and `same_as` are one VOA | `reason`: who decided, when and why |

`reason` is set exactly for `theorem` and `decision` (a CHECK), and equal characters are not a value of `how`.
Following `same_as` from any construction of a VOA leads to its defining construction: the *chain* of the VOA
([db-schema.md](db-schema.md), "The chain of a VOA"). With three or more constructions a statement is about the
construction `same_as` names, which need not be the defining one; a reader who words "equal by ..." should name that
construction. The defining construction and the primary one are the same unless another primary was chosen. When more
becomes known, the tools can change what a row says (`how`, `same_as`, `reason`, its identities; a proven identity
recorded later replaces a decision), but never its `id`, `content_key` or `spec`. A decision records a person's
judgement with its reason; it is not a proof, and a reader should present it as what it is.

**`construction.current_group`.** For a construction that is a simple-current extension of the blocks its spec lists:
the whole group of its currents in standard form (`Z2`, `Z6`, `Z2xZ4`: invariant factors, each dividing the next).
NULL when the construction is no such extension, or when the group is not decided. The name can show less than this
group, because it writes parts of an extension as atoms: `U1(4) x Ex(E6,1 x M(7,6)_D; Z3)` is stored as one extension
by one generator of order 6, and its `current_group` is `Z6` ([voa-names.md](voa-names.md), "The whole group of a
construction"). Use this column, not a parse of the name, when the size of the group is wanted (|G| is the product of
the factors).

**`realization.row_map`**: JSON, module of the construction → canonical primary of the vector's datum. It belongs to
the module order of that construction's spec, so two constructions of one VOA can have different row maps.

**`identity`, `identity_side`, `construction_identity`.** The proven identities of `data/voa/identities.json`, as rows.
`kind` is `list` (the constructions of its `identity_side` rows are one VOA; any number of sides), `rule` (a rule of
the naming code, such as `e8-split`) or `symmetry` (interchangeable outputs of a step of a recipe, or copies of an
ambient VOA; its parameters in `body`, JSON). `basis` is `theorem` (stated in `reference`) or `standard` (a textbook
fact whose argument is in `reference`). A `standard` identity is not stored without `reviewed`, which says who
confirmed it (a CHECK). Only identities with a reference are stored; nothing known only from equal characters is an
identity.

**`vector_relation`, `vector_relation_member`, `voa_invariant`.** A relation is about a set of VOAs of one vector, of
any size: one relation with seven members says that the seven are pairwise different. `status` is `different` (then
`evidence_kind`, `evidence` and `reference` are required) or `unknown` (looked at; not known whether some of them are
one VOA). `evidence_kind` `v1` means that the Lie algebras V_1 of the members differ: each member has a
`voa_invariant` row of kind `v1` (the Lie algebra with its levels, e.g. `D4,12 A2,6`), the values are pairwise
different, and each equals what a construction of the VOA states. `text` means: see `evidence`. `decided_by` and
`decided_at` say who recorded the relation and when. There is no status "same": VOAs that are one VOA are one row of
`voa`. An invariant is never overwritten: a record that gives another value is a conflict, unless it names the value
it corrects.

**`pending_construction`.** A construction that has the characters of the vector, arrived when the vector already
carried VOAs, and that nothing recorded calls one of them or a different VOA. It is neither a VOA nor a construction
of one (triggers keep the two tables disjoint). `source` and `first_seen` say where and when it was seen first. It is
a list of questions for a person, not a failure.

**`retired_label`.** A VOA label whose row was merged into another VOA (the two were found to be one VOA).
`replaced_by` is a foreign key to `voa(label)`, so it always names a live VOA, and the construction with the retired
row's `content_key` is a construction of that VOA. `replaced_by` is NULL only when nothing records which VOA that
construction is (it is pending); then the label redirects nowhere. Do not parse `reason`: what a retired label was is
the construction with its `content_key` (query below).

**Views.** Two views give the shape of the schema-7 tables:

- `voa_shown`: one row per VOA with the columns of the old `voa` in the old order (`id`, `label`, `content_key`,
  `name`, `name_tex`, `c`, `family`, `construction`, `reference`; `content_key`, `name`, `name_tex`, `family` and
  `construction`, the spec, are those of the primary construction), then `primary_construction`, `current_group` (of
  the primary construction) and `n_constructions`;
- `voa_vector`: one row per VOA, `voa_id`, `vector_id`, `row_map` (of the primary construction): the old
  `voa_realization` for the VOAs.

The names `voa` and `voa_realization` are not kept as views of the old shape: `voa` is the name of the new table,
whose row is what the name says.

## What a reader can rely on

The schema enforces these rules with CHECKs, foreign keys and 17 triggers, which refuse any write that would break
them. `voa-admin rcft same-characters` tests them all (and that every vector with several VOAs is decided); every
merge report carries its result, and the migration fails unless it passes.

1. **Any number of VOAs per character vector, any number of constructions per VOA.** Nothing may assume one or two.
2. **A VOA has exactly one character vector**, and each of its constructions realizes it (one `realization` row per
   construction). Triggers refuse a second vector for a VOA, also through an UPDATE.
3. A VOA has exactly one defining construction and exactly one primary construction, both its own. Every other
   construction names in `same_as` a construction of the same VOA, and the chain ends at the defining one.
4. A construction is stored once (`content_key` is UNIQUE) and belongs to one VOA.
5. `retired_label.replaced_by`, when set, is the label of a live VOA (never a chain), and the construction with the
   retired row's `content_key` is a construction of that VOA.
6. Labels are never reused, and a label names a VOA, not a construction. The `id` and `label` of a VOA, the `id` and
   `content_key` of a construction and the `label` of a retired label never change, and none of these rows is ever
   replaced by another with the same key (`INSERT OR REPLACE` is refused). A label keeps its meaning.
7. A pending construction is not a stored construction and not a VOA.
8. All values are exact (text); there are no floats.

## How the tools fill the tables

**The merge** (`scripts/update-rcft-db.py`) places every construction of a merge plan with one rule:

- the construction is stored and realizes the vector: nothing changes;
- it is stored and its VOA has another vector: the result is blocked (a VOA has one vector);
- the vector carries no VOA: a new VOA, with this as its defining construction;
- the vector carries VOAs: `voa-admin rcft decide` reports what is known, and nothing is decided by the characters.
  - One VOA with a VOA of the vector by construction, by a proven identity, or by a recorded theorem or decision: a
    further construction of that VOA, with `how`, `same_as` and its identities or reason.
  - Recorded as different from every VOA of the vector: a new VOA, with its relation and invariants.
  - Anything else: a row of `pending_construction`, listed in the merge report under `occupied_vectors.pending`.
    `--accept-on-occupied --reason TEXT` stores such constructions as new VOAs on a person's word; the check then fails
    on their vectors until a relation is recorded.

**The identification** (`simple-voa-identification`) returns every group of matching constructions, one group per
canonical form, not one winner. The merge stores the representative of the first group in a stated order (catalogue
constructions first, fewer blocks first, a product with V_E8 factors before one with V_D16+, then by name) and
reports the others: they are neither stored nor pending (`other_groups` in the report, all of them in
`db/merge-reports/<ts>-other-groups.json`).

**The record of decisions**, `data/voa/same-characters.json`, is what a person writes before the database holds it:
per vector, its VOAs (each a group of constructions by content key; a group of several constructions needs
`"same": {"how": "theorem" or "decision", "reference": ...}`) and relations between any number of them. The shipped
record holds the 17 holomorphic vectors of c = 16 and c = 24 that carry 2 to 7 VOAs (V_E8^2 and V_D16+; Schellekens'
list), each relation `different` by V_1 with its reference. It is compiled into `voa-admin`; `--decisions FILE` uses
another. `scripts/update-rcft-db.py --record-decisions` brings the tables in line with it for every vector with
several VOAs: it writes the relations and invariants the tables lack, merges VOAs that the record, a construction form
or an identity calls one VOA, places the pending constructions that are now decided, and restates every chain.
`voa-admin rcft same-characters --template 1` prints an entry to fill in for each undecided vector; as printed it
decides nothing and is refused.

**The proven identities**, `data/voa/identities.json`, are compiled in as well. A new `rcft.db` gets them at its first
merge, and the tools then read the identities of the database they are given (`voa-admin rcft identities --rcft R`
compares the tables with the built-in file, `--record` writes them).

**VOAs found to be one.** `scripts/update-rcft-db.py --merge-stored-twice` merges VOAs of one vector that are one VOA
by construction or by a proven identity (`voa-admin rcft twice` lists them with the link that proves it). `--also
KEEP=MERGE --reason TEXT` merges two VOAs that a person calls one (`how = 'decision'`, with the reason, for that pair
only). The VOA with the smaller id keeps its label; the constructions of the other become its constructions and its
label is retired with `replaced_by`. Nothing leaves `rcft.db`.

**Nothing is removed or replaced without a record.** A row that a write removes or replaces (the row of a merged VOA,
a relation that a larger one replaces, a corrected invariant, a placed pending row, a recorded link that the chain no
longer needs, the rows of a deleted vector) is listed in full in the report and in `archive.db` (`merge_log.deleted`).
Every write keeps a copy of the database first, unless `--no-backup` is given.

## Queries

All queries only read. Parameters are written `:label`, `:vector`, and so on.

### One VOA

```sql
-- the VOA as shown (name, family and group of its primary construction)
SELECT * FROM voa_shown WHERE label = :label;

-- its constructions, the primary one first, each with how it is known to be this VOA and which construction that
-- statement links it to (same_as; NULL for the defining one)
SELECT c.id, c.name, c.family, c.current_group, c.how, c.same_as, p.name AS same_as_name, c.reason,
       c.id = v.primary_construction AS is_primary, r.row_map
FROM construction c
JOIN voa v ON v.id = c.voa_id
JOIN realization r ON r.construction_id = c.id
LEFT JOIN construction p ON p.id = c.same_as
WHERE v.label = :label
ORDER BY (c.id != v.primary_construction), c.id;

-- the identities its constructions with how = 'identity' use
SELECT c.name, i.id, i.statement, i.basis, i.reference
FROM construction c
JOIN voa v ON v.id = c.voa_id
JOIN construction_identity ci ON ci.construction_id = c.id
JOIN identity i ON i.id = ci.identity_id
WHERE v.label = :label
ORDER BY c.id, i.id;

-- its character vector (exactly one)
SELECT cv.label, cv.a, cv.status, x.row_map
FROM voa v JOIN voa_vector x ON x.voa_id = v.id JOIN character_vector cv ON cv.id = x.vector_id
WHERE v.label = :label;

-- its invariants, and the labels that redirect to it
SELECT i.kind, i.value, i.source FROM voa_invariant i JOIN voa v ON v.id = i.voa_id WHERE v.label = :label;
SELECT label, reason, retired_at FROM retired_label WHERE kind = 'voa' AND replaced_by = :label ORDER BY label;
```

### One character vector

```sql
-- its VOAs (any number), as shown
SELECT s.label, s.name, s.family, s.n_constructions
FROM voa_shown s JOIN voa_vector x ON x.voa_id = s.id JOIN character_vector cv ON cv.id = x.vector_id
WHERE cv.label = :vector ORDER BY s.id;

-- what is recorded about them: the relations, each over a set of its VOAs
SELECT vr.id, vr.status, vr.evidence_kind, vr.evidence, vr.reference, vr.decided_by, vr.decided_at
FROM vector_relation vr JOIN character_vector cv ON cv.id = vr.vector_id
WHERE cv.label = :vector ORDER BY vr.id;
SELECT m.relation_id, v.label, i.value AS v1
FROM vector_relation_member m
JOIN vector_relation vr ON vr.id = m.relation_id
JOIN character_vector cv ON cv.id = vr.vector_id
JOIN voa v ON v.id = m.voa_id
LEFT JOIN voa_invariant i ON i.voa_id = v.id AND i.kind = 'v1'
WHERE cv.label = :vector ORDER BY m.relation_id, v.id;

-- the constructions with these characters that are not placed
SELECT p.name, p.family, p.first_seen, p.source
FROM pending_construction p JOIN character_vector cv ON cv.id = p.vector_id
WHERE cv.label = :vector ORDER BY p.name;
```

Two VOAs of a vector are *different* when a relation with status `different` has both as members; else *unknown* when
a relation `unknown` has both; else nothing is recorded and the vector is undecided (`voa-admin rcft same-characters`
then exits 1). A vector with one VOA has no relation. A pending construction should be shown as "a construction with
these characters; whether it is one of the VOAs above is not recorded", never as a VOA.

### What a retired label was

```sql
SELECT rl.label, rl.replaced_by, rl.retired_at, c.name, c.how, c.reason
FROM retired_label rl LEFT JOIN construction c ON c.content_key = rl.content_key
WHERE rl.kind = 'voa' ORDER BY rl.label;
```

### Several VOAs, several constructions

```sql
-- vectors with several VOAs
SELECT cv.label, COUNT(*) AS voas
FROM voa_vector x JOIN character_vector cv ON cv.id = x.vector_id
GROUP BY x.vector_id HAVING COUNT(*) > 1 ORDER BY cv.label;

-- VOAs with several constructions
SELECT label, name, n_constructions FROM voa_shown WHERE n_constructions > 1 ORDER BY label;
```

### The three counts

```sql
SELECT COUNT(*) FROM character_vector WHERE status IN ('identified', 'classified');   -- vectors with a VOA
SELECT COUNT(*) FROM voa;                                                            -- VOAs
SELECT COUNT(*) FROM construction;                                                   -- constructions
```

These are three different numbers and must be labelled so; `voa-admin rcft counts --rcft db/rcft.db` prints them with
the related numbers ([db-schema.md](db-schema.md), "The three counts"). The number of VOAs is exact when no relation is
`unknown` (`SELECT COUNT(DISTINCT vector_id) FROM vector_relation WHERE status = 'unknown'` is 0); otherwise it is an
upper bound, because the members of an `unknown` relation are counted as separate VOAs. Pending constructions are in
none of the three.

## Reading schema 7 and schema 8

A reader written for schema 7 needs two table names changed; the first nine columns of `voa_shown` are the columns of
the old `voa` in the old order:

```python
version = con.execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone()[0]
if version == "8":
    voas = con.execute("SELECT id, label, content_key, name, name_tex, c, family, construction, reference "
                       "FROM voa_shown ORDER BY id")
    real = con.execute("SELECT voa_id, vector_id, row_map FROM voa_vector ORDER BY voa_id, vector_id")
elif version == "7":
    voas = con.execute("SELECT id, label, content_key, name, name_tex, c, family, construction, reference "
                       "FROM voa ORDER BY id")
    real = con.execute("SELECT voa_id, vector_id, row_map FROM voa_realization ORDER BY voa_id, vector_id")
else:
    raise SystemExit(f"rcft.db is at schema {version}: this reader knows 7 and 8")
```

What a migrated file shows differently: the rows of schema 7 that turn out to be further constructions of a VOA are no
longer VOAs (their labels are retired with `replaced_by`), so `voa_shown` can have fewer rows than the old `voa`; no
id, label, name or family of the other rows changes. Assumptions that schema 8 makes wrong: one construction per VOA
(a VOA has a list of constructions), one VOA per vector, and one row map per VOA (each construction has its own; the
primary one's is in `voa_vector`).

## What schema 8 does not decide

- **The other groups of an identification** are reported by the merge (`other_groups`, all of them in
  `db/merge-reports/<ts>-other-groups.json`), but neither stored nor pending: this version does not store them. Where
  they are different VOAs (as `M(4,3) x V_D16+` beside `M(4,3) x V_E8^2`), the database holds only the first group's
  VOA until a merge brings the other construction as the construction of a plan; it is then placed like any other
  (pending, or a new VOA when the record of decisions calls it different).
- **Groups are not VOAs.** The identification groups constructions by canonical form. Two groups can still be one VOA
  (for example two extensions related by a diagram automorphism of a block): nothing records that unless an identity
  or a decision does.
- **`unknown` is a stored status**, and the checks pass with it. The VOA count is then an upper bound;
  `voa-admin rcft counts` reports `vectors_with_an_unknown_relation`.
