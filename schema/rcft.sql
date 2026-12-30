-- rcft.db: the exact production database (public). doc/db-schema.md.
--
-- Rules: mathematics and status only; no floats anywhere; rationals are TEXT "p/q"; cyclotomic
-- numbers are JSON {"N": N, "c": [phi(N) rationals]} (power basis of Q(zeta_N)); lists and matrices
-- are JSON; object indices are canonical positions (core/canonical); ids are internal and labels
-- append-only. Anyon Atlas data is stored even where computable (authoritative; cross-checked
-- exactly at import). The only external references are Anyon Atlas record ids.

PRAGMA foreign_keys = ON;

CREATE TABLE meta (
    key   TEXT PRIMARY KEY,      -- schema_version, updated_at, atlas_generated_at, atlas_sha256
    value TEXT NOT NULL
);

-- ---------------------------------------------------------------- modular data
CREATE TABLE modular_data (
    id          INTEGER PRIMARY KEY,
    label       TEXT NOT NULL UNIQUE,     -- rank.ordT.letters, e.g. "4.6.b"
    content_key TEXT NOT NULL UNIQUE,     -- sha256 of the canonical JSON
    rank        INTEGER NOT NULL,
    conductor   INTEGER NOT NULL,         -- N = ord T; S_hat lies in Q(zeta_N)
    c_mod8      TEXT NOT NULL,            -- "p/q" in [0, 8)
    h           TEXT NOT NULL,            -- JSON ["p/q", ...], twists mod 1, canonical order
    s_hat       TEXT NOT NULL,            -- JSON rank x rank of cyclotomic numbers, S/S_00
    dual        TEXT NOT NULL,            -- JSON [canonical position of the conjugate]
    n_selfdual  INTEGER NOT NULL,         -- positions 1..n_selfdual
    n_pairs     INTEGER NOT NULL          -- representatives, then their conjugates aligned
);

CREATE TABLE modular_data_ref (
    md_id      INTEGER NOT NULL REFERENCES modular_data(id),
    source     TEXT NOT NULL CHECK (source = 'anyon-atlas'),
    ref        TEXT NOT NULL,             -- record id, e.g. "B11-00119"
    object_map TEXT NOT NULL,             -- JSON: canonical position of each Atlas object index
    PRIMARY KEY (source, ref)
);

CREATE TABLE md_fusion (                  -- sparse, canonical positions, i <= j
    md_id INTEGER NOT NULL REFERENCES modular_data(id),
    i INTEGER NOT NULL, j INTEGER NOT NULL, k INTEGER NOT NULL, n INTEGER NOT NULL CHECK (n > 0),
    PRIMARY KEY (md_id, i, j, k)
);

CREATE TABLE md_property (
    md_id INTEGER PRIMARY KEY REFERENCES modular_data(id),
    tags  TEXT NOT NULL,                  -- JSON: the Atlas property tags
    flags TEXT NOT NULL,                  -- JSON {prime, pointed, self_dual, spin, multiplicity_free,
                                          --   integer_dimensions, weakly_integral, pseudo_unitary,
                                          --   completely_anisotropic, fusion_simple, ...}
    second_fs_indicators TEXT NOT NULL,   -- JSON [nu_2], canonical order
    fs_exponent INTEGER NOT NULL,
    largest_fusion_coefficient INTEGER NOT NULL,
    chern_simons_eligibility TEXT         -- JSON as given by the Atlas (pseudo-unitary data only)
);

CREATE TABLE md_symmetry (
    md_id INTEGER PRIMARY KEY REFERENCES modular_data(id),
    aut_order INTEGER NOT NULL,           -- |Aut(MTC)| (ours = the Atlas modular-data symmetry group)
    automorphisms TEXT,                   -- JSON list of permutations (canonical), NULL if |Aut| > 5040
    atlas_group TEXT,                     -- JSON {name, latex, id (SmallGroup), abelian, invariant_factors}
    fusion_ring_groups TEXT               -- JSON as given by the Atlas
);

CREATE TABLE md_invertible (
    md_id INTEGER NOT NULL REFERENCES modular_data(id),
    objects TEXT NOT NULL,                -- JSON canonical positions
    generators TEXT NOT NULL,
    grp TEXT NOT NULL,                    -- JSON {name, latex, order, invariant_factors}
    PRIMARY KEY (md_id, objects)
);

CREATE TABLE md_decomposition (           -- prime factors; decomposition 0 = primeFactors, k >= 1 = alternatives
    md_id INTEGER NOT NULL REFERENCES modular_data(id),
    decomposition INTEGER NOT NULL,
    factor INTEGER NOT NULL,
    factor_ref TEXT NOT NULL,             -- Atlas id of the factor
    factor_md_id INTEGER REFERENCES modular_data(id),   -- NULL when the factor is outside rcft.db
    objects TEXT NOT NULL,                -- JSON canonical positions of the factor's objects here
    PRIMARY KEY (md_id, decomposition, factor)
);

CREATE TABLE md_condensable_algebra (
    id INTEGER PRIMARY KEY,
    md_id INTEGER NOT NULL REFERENCES modular_data(id),
    state TEXT NOT NULL,                  -- matched | rejected-* | unresolved-*  (Atlas)
    guaranteed INTEGER NOT NULL,          -- 0/1 (Atlas flag)
    lagrangian INTEGER NOT NULL,          -- 0/1: a rank-1 condensate (the holomorphic extension)
    multiplicities TEXT NOT NULL,         -- JSON n_a, canonical order
    h_a TEXT,                             -- JSON (Atlas hA)
    condensate_refs TEXT,                 -- JSON Atlas ids of the condensates
    modular_invariants TEXT,              -- JSON (z matrices in canonical order, Gram data)
    flags TEXT NOT NULL                   -- JSON (onlyInvertible, pointedAmbient, tannakianRegular, ...)
);

CREATE TABLE md_fusion_subcategory (
    id INTEGER PRIMARY KEY,
    md_id INTEGER NOT NULL REFERENCES modular_data(id),
    kind TEXT NOT NULL CHECK (kind IN ('fusion', 'tannakian', 'super-tannakian')),
    objects TEXT NOT NULL,                -- JSON canonical positions
    generators TEXT,
    groups TEXT,                          -- JSON (tannakian: the group(s), SmallGroup ids)
    ref TEXT                              -- Atlas id of the subcategory as a datum, when listed
);

CREATE TABLE md_realization (
    id INTEGER PRIMARY KEY,
    md_id INTEGER NOT NULL REFERENCES modular_data(id),
    kind TEXT NOT NULL,                   -- lie | abelian | product | whitelist | known-product | ...
    latex TEXT,
    data TEXT NOT NULL                    -- JSON: the Atlas entry (factor ids, K-matrices, quotient groups, witnesses)
);

CREATE TABLE md_fermionic_sector (
    md_id INTEGER NOT NULL REFERENCES modular_data(id),
    fermion INTEGER NOT NULL,             -- canonical position
    rank INTEGER NOT NULL,
    supermodular_refs TEXT NOT NULL,      -- JSON Atlas F... ids
    PRIMARY KEY (md_id, fermion)
);

-- ---------------------------------------------------------------- characters (Part I, Sec. 2.6)
CREATE TABLE character_space (
    id INTEGER PRIMARY KEY,
    label TEXT NOT NULL UNIQUE,           -- <md label>.<c slug>, e.g. "3.16.a.33o2"
    content_key TEXT NOT NULL UNIQUE,     -- sha256(md content key, c)
    md_id INTEGER NOT NULL REFERENCES modular_data(id),
    c TEXT NOT NULL,                      -- exact central charge
    lambda TEXT NOT NULL,                 -- JSON bijective exponents (rationals), canonical (reduced) rows
    chi TEXT NOT NULL,                    -- JSON characteristic matrix (rationals)
    resonant TEXT NOT NULL DEFAULT '[]',  -- JSON [[n, i, j, "p/q"], ...]: the entries of Xi[n] left free by the
                                          -- recursion at resonances n + Lambda_i - Lambda_j = 0 (degenerate T)
    a_to_p TEXT NOT NULL,                 -- JSON exact affine map from a to P(J)
    principal TEXT NOT NULL,              -- JSON: which coefficients make up a
    completeness TEXT NOT NULL CHECK (completeness IN ('bootstrap', 'classification', 'partial', 'counted')),
                                          -- counted (schema 3): the bootstrap is complete but its candidates are
                                          -- over the processing limit (200,000): only their number is stored
    candidate_count INTEGER CHECK (candidate_count IS NULL OR candidate_count >= 0),
                                          -- schema 6: the VOA character candidates of a counted space, counted
                                          -- as Aut orbits: the admissible characters that pass Lemma G (more than
                                          -- 200,000, so the rest of the pipeline is not run); kept if the space is
                                          -- analysed later. Schema 3-5 meaning (the bootstrap's candidates before
                                          -- the exclusion tests) survives only while candidate_state = 'pending'
    candidate_state TEXT CHECK (candidate_state IS NULL OR candidate_state IN ('exact', 'pending')),
                                          -- schema 6, counted spaces: 'exact' = candidate_count is the schema-6
                                          -- orbit count; 'pending' = not computed yet (candidate_count, if set, is
                                          -- an earlier number to be replaced); NULL on other spaces
    admissible_count INTEGER CHECK (admissible_count IS NULL OR admissible_count >= 0),
                                          -- schema 6: the admissible characters of the space (integral,
                                          -- non-negative Virasoro multiplicities, vacuum multiplicity 1) as
                                          -- vectors, NOT reduced by Aut; NULL = not known or not applicable (c <= 1)
    admissible_depth TEXT CHECK (admissible_depth IS NULL OR admissible_depth = 'all'
                                 OR (admissible_depth GLOB '[1-9]*' AND admissible_depth NOT GLOB '*[^0-9]*')),
                                          -- the order through which non-negativity was checked: 'all' = proved at
                                          -- every order, or a q-order (decimal)
    admissible_source TEXT CHECK (admissible_source IS NULL OR admissible_source IN ('external', 'rh-box')),
                                          -- external: an admissible population imported from an external
                                          -- enumeration; rh-box: the certified box of the RH search
    candidate_source TEXT,                -- schema 7: the source of the space's candidate set in candidates.db
                                          -- ('pipeline', or the source of an imported set); NULL: no set (candidate_count, if
                                          -- any, is a count only)
    viable_count INTEGER CHECK (viable_count IS NULL OR viable_count >= 0),
                                          -- schema 7: orbits of the space's viable set in candidates.db: the
                                          -- candidates that glue with every known partner and pass the commutant test
                                          -- (all known partners: their hypotheses assumed; the class of the paper);
                                          -- NULL: not computed
    viable_count_proved INTEGER CHECK (viable_count_proved IS NULL OR viable_count_proved >= 0),
                                          -- schema 7: the same with only the partners whose existence needs no
                                          -- hypothesis (a count only; backend)
    label_high INTEGER NOT NULL DEFAULT 0 CHECK (label_high >= 0),
                                          -- schema 7: the largest n of a vector label <space>.<n> ever given, live
                                          -- or retired; new vector labels continue after it
    CHECK (completeness != 'counted' OR candidate_count IS NOT NULL OR candidate_state IS 'pending'),
    CHECK ((admissible_count IS NULL) = (admissible_depth IS NULL)
           AND (admissible_count IS NULL) = (admissible_source IS NULL)),
    UNIQUE (md_id, c)
);

CREATE TABLE character_vector (
    id INTEGER PRIMARY KEY,
    label TEXT NOT NULL UNIQUE,           -- <space label>.<n>
    content_key TEXT NOT NULL UNIQUE,     -- sha256(space content key, a)
    space_id INTEGER NOT NULL REFERENCES character_space(id),
    a TEXT NOT NULL,                      -- JSON integer vector: the representative (smallest a) of its Aut orbit
    status TEXT NOT NULL CHECK (status IN ('identified', 'classified')),
                                          -- schema 7: open candidates are not rows; they live in candidates.db
    orbit_size INTEGER NOT NULL DEFAULT 1 -- vectors in the Aut(modular datum) orbit: one candidate (schema 2)
);

-- ---------------------------------------------------------------- VOAs and their constructions (schema 8)
-- doc/db-schema.md and doc/schema8.md.
-- A character vector does not determine a VOA: a vector carries any number of VOAs and a VOA has any number of
-- constructions. A row of `voa` is ONE VOA (what a label names); a row of `construction` is one charlib spec; every
-- construction says of which VOA it is a construction and how that is known. Nothing here assumes one or two.
CREATE TABLE voa (
    id INTEGER PRIMARY KEY,
    label TEXT NOT NULL UNIQUE,           -- V<c slug>.<n>; append-only, never reused (retired_label)
    c TEXT NOT NULL,
    primary_construction INTEGER NOT NULL,
                                          -- the construction whose name, TeX form and family the VOA shows (the view
                                          -- voa_shown). A choice of presentation: any construction of the VOA, changed
                                          -- by one UPDATE. Default: the VOA's first stored construction
    reference TEXT,                       -- literature and remarks on the VOA itself (not on one construction); plain text
    FOREIGN KEY (primary_construction, id) REFERENCES construction(id, voa_id) DEFERRABLE INITIALLY DEFERRED
                                          -- the primary construction is a construction of THIS VOA (deferred: a VOA and
                                          -- its first construction are written in one transaction, the VOA first)
);

CREATE TABLE construction (
    id INTEGER PRIMARY KEY,
    content_key TEXT NOT NULL UNIQUE,     -- sha256 of the canonical charlib spec: a spec is stored once
    spec TEXT NOT NULL,                   -- JSON canonical charlib spec (schema 7: voa.construction)
    name TEXT NOT NULL,                   -- doc/voa-names.md: computed from the spec (lib/charlib/naming), or, when
                                          -- name_tex is NULL, a pure-text description
    name_tex TEXT,                        -- the TeX form of name; NULL for a described construction
    family TEXT NOT NULL CHECK (family IN ('holomorphic', 'exotic', 'minimal', 'minimal-D', 'minimal-E', 'affine',
                                           'affine-ext', 'lattice', 'parafermion', 'product', 'extension', 'orbifold',
                                           'commutant')),
                                          -- the outermost step of the construction
    current_group TEXT CHECK (current_group IS NULL OR (current_group GLOB 'Z[1-9]*' AND current_group NOT GLOB '*[^Zx0-9]*')),
                                          -- when the construction is a simple-current extension of the product of the
                                          -- blocks its spec lists: the WHOLE group of the currents, in standard form
                                          -- (invariant factors, "Z6", "Z2xZ12"), computed from the spec
                                          -- (charlib::current_group_of). A name can write a part of the extension as
                                          -- an atom (U1(4) for Ex(U1(16); Z2), M(p,q)_D), so the whole group cannot be
                                          -- read off the name. NULL: not such an extension, or the group is not decided
    voa_id INTEGER NOT NULL REFERENCES voa(id),
    how TEXT NOT NULL CHECK (how IN ('defining', 'construction', 'identity', 'theorem', 'decision')),
                                          -- why it is a construction of voa_id: a statement about THIS construction
                                          -- and the construction `same_as` (the two are one VOA), nothing else.
                                          --   defining:     the construction the VOA was stored with; nothing to justify
                                          --                 (exactly one per VOA; not necessarily the primary one)
                                          --   construction: equal by construction to `same_as` (one construction_form,
                                          --                 or one canonical form without any identity;
                                          --                 lib/charlib/naming)
                                          --   identity:     one canonical form with `same_as` by the proven identities
                                          --                 listed in construction_identity (a sufficient set)
                                          --   theorem:      one VOA with `same_as` by the theorem cited in `reason`
                                          --   decision:     one VOA with `same_as` by a person's decision, in `reason`
                                          --                 (who, when, why): the text of THAT decision
    reason TEXT,                          -- theorem: the reference; decision: who, when, why
    reference TEXT,                       -- literature and remarks on this construction; plain text
    same_as INTEGER,                      -- the construction of the SAME VOA that `how` links this one to; NULL exactly
                                          -- for the defining construction. Following same_as from any construction
                                          -- ends at the defining one: the chain of the VOA (doc/db-schema.md "The
                                          -- chain of a VOA"; `voa-admin rcft chain` computes it, `rcft same-characters`
                                          -- checks every link)
    CHECK ((how IN ('theorem', 'decision')) = (reason IS NOT NULL)),
    CHECK (reason IS NULL OR length(trim(reason)) > 0),
    CHECK ((how = 'defining') = (same_as IS NULL)),
    CHECK (same_as IS NULL OR same_as != id),
    UNIQUE (id, voa_id),                  -- the target of voa.primary_construction and of same_as
    FOREIGN KEY (same_as, voa_id) REFERENCES construction(id, voa_id) DEFERRABLE INITIALLY DEFERRED
                                          -- same_as is a construction of THIS VOA (deferred: the constructions of a VOA
                                          -- that is merged into another move in one transaction)
);
CREATE UNIQUE INDEX construction_defining ON construction(voa_id) WHERE how = 'defining';  -- at most one per VOA
CREATE INDEX construction_voa ON construction(voa_id);

-- a construction realizes a vector; the row map belongs to the module order of the spec.
-- INVARIANT: a VOA has exactly ONE character vector. A vector carries any number of VOAs and a VOA has any number of
-- constructions, but all constructions of a VOA realize the same single vector (the characters of a VOA are one
-- vector of its datum, up to the datum's automorphisms: one row). The triggers refuse a second vector for a VOA;
-- `voa-admin rcft same-characters` tests on every run that every VOA has exactly one and that each of its
-- constructions realizes it. Readers of the database rely on it.
CREATE TABLE realization (
    construction_id INTEGER NOT NULL REFERENCES construction(id),
    vector_id INTEGER NOT NULL REFERENCES character_vector(id),
    row_map TEXT NOT NULL,                -- JSON: module of the construction -> canonical primary
    PRIMARY KEY (construction_id, vector_id)
);
CREATE TRIGGER realization_one_vector_per_voa BEFORE INSERT ON realization
WHEN EXISTS (SELECT 1 FROM realization r JOIN construction c ON c.id = r.construction_id
             WHERE c.voa_id = (SELECT voa_id FROM construction WHERE id = NEW.construction_id) AND r.vector_id != NEW.vector_id)
BEGIN
    SELECT RAISE(ABORT, 'realization: a VOA has exactly one character vector');
END;
CREATE TRIGGER realization_vector_fixed BEFORE UPDATE OF construction_id, vector_id ON realization
BEGIN
    SELECT RAISE(ABORT, 'realization: delete and insert; a VOA has exactly one character vector');
END;
CREATE TRIGGER construction_one_vector_per_voa BEFORE UPDATE OF voa_id ON construction
WHEN EXISTS (SELECT 1 FROM realization mine, realization r JOIN construction c ON c.id = r.construction_id
             WHERE mine.construction_id = NEW.id AND c.voa_id = NEW.voa_id AND r.vector_id != mine.vector_id)
BEGIN
    SELECT RAISE(ABORT, 'construction: the VOA it would join has another character vector');
END;
-- A stored construction is never replaced: INSERT OR REPLACE with an id or a content key that is stored would delete
-- that row and put another in its place (another VOA for the realizations that point to the id) without any of the
-- triggers above firing. Refused whatever the conflict clause of the statement is.
CREATE TRIGGER construction_not_replaced BEFORE INSERT ON construction
WHEN EXISTS (SELECT 1 FROM construction WHERE id = NEW.id OR content_key = NEW.content_key)
BEGIN
    SELECT RAISE(ABORT, 'construction: a construction with this id or content key is stored; a construction is never replaced');
END;
-- the id and the content key of a construction never change (the key is the sha256 of the spec; realizations, the
-- identities, same_as and the pending list refer to them)
CREATE TRIGGER construction_key_fixed BEFORE UPDATE OF id, content_key ON construction
WHEN NEW.id IS NOT OLD.id OR NEW.content_key IS NOT OLD.content_key
BEGIN
    SELECT RAISE(ABORT, 'construction: the id and the content key of a construction never change');
END;

-- the proven identities between constructions (data/voa/identities.json as tables; doc/voa-names.md, "Proven
-- identities"). The tools take the identities from here when they are given the database.
CREATE TABLE identity (
    id TEXT PRIMARY KEY,
    kind TEXT NOT NULL CHECK (kind IN ('list', 'rule', 'symmetry')),
                                          -- list: the constructions of identity_side are one VOA; rule: a rule of
                                          -- lib/charlib/naming (e8-split); symmetry: interchangeable outputs of a
                                          -- step of a recipe, or copies of an ambient VOA (parameters in body)
    statement TEXT NOT NULL,
    basis TEXT NOT NULL CHECK (basis IN ('theorem', 'standard')),
                                          -- theorem: stated in the reference; standard: a textbook fact whose argument
                                          -- is in `reference`, without a citation
    reference TEXT NOT NULL,
    reviewed TEXT,                        -- who confirmed it and when; a `standard` identity is not stored without it
                                          -- (an argument that nobody has reviewed is not stored)
    note TEXT,
    body TEXT,                            -- JSON parameters of a symmetry ({"rule", "interchangeable"} or
                                          -- {"ambient", "interchangeable"}); NULL otherwise
    CHECK (basis != 'standard' OR reviewed IS NOT NULL)
);
CREATE TABLE identity_side (
    identity_id TEXT NOT NULL REFERENCES identity(id),
    n INTEGER NOT NULL,                   -- 0, 1, ...: any number of sides
    spec TEXT NOT NULL,                   -- JSON charlib spec
    name TEXT NOT NULL,
    PRIMARY KEY (identity_id, n)
);
CREATE TABLE construction_identity (      -- how = 'identity': the identities without which the construction would not
    construction_id INTEGER NOT NULL REFERENCES construction(id),   -- have the canonical form of its VOA
    identity_id TEXT NOT NULL REFERENCES identity(id),
    PRIMARY KEY (construction_id, identity_id)
);

-- what is known about the VOAs of one vector: a statement about a SET of them (any size). Every pair of VOAs of a
-- vector must be covered by a relation; a pair that none covers is "undecided", which the checks report and nothing
-- stores (`voa-admin rcft same-characters` exits 1).
CREATE TABLE vector_relation (
    id INTEGER PRIMARY KEY,
    vector_id INTEGER NOT NULL REFERENCES character_vector(id),
    status TEXT NOT NULL CHECK (status IN ('different', 'unknown')),
                                          -- different: the members are pairwise non-isomorphic; unknown: looked at,
                                          -- not known whether some of them are one VOA
    evidence_kind TEXT,                   -- 'v1' (the Lie algebras V_1 differ: the values are voa_invariant rows of
                                          -- kind v1, pairwise different) | 'text'
    evidence TEXT,                        -- plain text
    reference TEXT,
    decided_by TEXT NOT NULL,             -- a person, or the record it was taken from
    decided_at TEXT NOT NULL,             -- ISO date (and time)
    CHECK (status != 'different' OR (evidence_kind IS NOT NULL AND evidence IS NOT NULL AND length(trim(evidence)) > 0
                                     AND reference IS NOT NULL AND length(trim(reference)) > 0))
);
CREATE TABLE vector_relation_member (
    relation_id INTEGER NOT NULL REFERENCES vector_relation(id),
    voa_id INTEGER NOT NULL REFERENCES voa(id),
    PRIMARY KEY (relation_id, voa_id)
);
CREATE TRIGGER vector_relation_member_on_vector BEFORE INSERT ON vector_relation_member
WHEN NOT EXISTS (SELECT 1 FROM vector_relation vr JOIN realization r ON r.vector_id = vr.vector_id
                 JOIN construction c ON c.id = r.construction_id WHERE vr.id = NEW.relation_id AND c.voa_id = NEW.voa_id)
BEGIN
    SELECT RAISE(ABORT, 'vector_relation_member: the VOA is not a VOA of the relation''s vector');
END;
-- the same for a member that is changed (the merge of two VOAs of one vector moves the members of the one to the other)
CREATE TRIGGER vector_relation_member_stays_on_vector BEFORE UPDATE OF relation_id, voa_id ON vector_relation_member
WHEN NOT EXISTS (SELECT 1 FROM vector_relation vr JOIN realization r ON r.vector_id = vr.vector_id
                 JOIN construction c ON c.id = r.construction_id WHERE vr.id = NEW.relation_id AND c.voa_id = NEW.voa_id)
BEGIN
    SELECT RAISE(ABORT, 'vector_relation_member: the VOA is not a VOA of the relation''s vector');
END;
-- a relation does not move to another vector (its members are VOAs of its vector)
CREATE TRIGGER vector_relation_vector_fixed BEFORE UPDATE OF vector_id ON vector_relation
WHEN NEW.vector_id IS NOT OLD.vector_id
BEGIN
    SELECT RAISE(ABORT, 'vector_relation: a relation stays on its vector; delete it and write another');
END;

CREATE TABLE voa_invariant (              -- facts that tell VOAs apart; exact values only
    voa_id INTEGER NOT NULL REFERENCES voa(id),
    kind TEXT NOT NULL,                   -- 'v1': the Lie algebra of the currents with levels, e.g. "D4,12 A2,6"
    value TEXT NOT NULL,
    source TEXT NOT NULL,                 -- 'spec' (stated by a construction of the VOA) | 'computed' | a reference
    PRIMARY KEY (voa_id, kind)
);

-- a construction that arrived on a vector that carries a VOA and is not placed: nothing records whether it is one of
-- the vector's VOAs or another. It is none of the stored constructions (the triggers), it is no VOA, and it stays
-- here until a decision places it (a to-do list for a person; doc/voa-names.md, "Several VOAs on one character
-- vector").
CREATE TABLE pending_construction (
    content_key TEXT NOT NULL,            -- sha256 of the canonical spec
    vector_id INTEGER NOT NULL REFERENCES character_vector(id),
    spec TEXT NOT NULL,                   -- JSON canonical charlib spec
    name TEXT NOT NULL,                   -- named among the constructions of its vector (stored and pending)
    name_tex TEXT,
    family TEXT NOT NULL,
    row_map TEXT NOT NULL,                -- JSON: module -> canonical primary
    first_seen TEXT NOT NULL,             -- ISO date and time
    source TEXT NOT NULL,                 -- where it came from: host and method, or the migration
    PRIMARY KEY (content_key, vector_id)
);
CREATE TRIGGER pending_construction_not_stored BEFORE INSERT ON pending_construction
WHEN EXISTS (SELECT 1 FROM construction WHERE content_key = NEW.content_key)
BEGIN
    SELECT RAISE(ABORT, 'pending_construction: this construction is stored');
END;
CREATE TRIGGER construction_not_pending BEFORE INSERT ON construction
WHEN EXISTS (SELECT 1 FROM pending_construction WHERE content_key = NEW.content_key)
BEGIN
    SELECT RAISE(ABORT, 'construction: this construction is pending; delete its pending rows in the same transaction first');
END;
-- the key of a pending row (its construction and its vector) never changes: an UPDATE could otherwise make it a stored
-- construction's key (the content key of a stored construction never changes either: construction_key_fixed)
CREATE TRIGGER pending_construction_key_fixed BEFORE UPDATE OF content_key, vector_id ON pending_construction
WHEN NEW.content_key IS NOT OLD.content_key OR NEW.vector_id IS NOT OLD.vector_id
BEGIN
    SELECT RAISE(ABORT, 'pending_construction: the construction and the vector of a pending row never change; delete it and write another');
END;

-- what a schema-7 reader calls voa and voa_realization, one row per VOA (doc/schema8.md): the VOA with
-- the name, TeX form, family and spec of its primary construction, and the vectors of a VOA with the row map of the
-- primary construction.
CREATE VIEW voa_shown AS
SELECT v.id AS id, v.label AS label, c.content_key AS content_key, c.name AS name, c.name_tex AS name_tex, v.c AS c,
       c.family AS family, c.spec AS construction, v.reference AS reference, v.primary_construction AS primary_construction,
       c.current_group AS current_group,
       (SELECT COUNT(*) FROM construction x WHERE x.voa_id = v.id) AS n_constructions
FROM voa v JOIN construction c ON c.id = v.primary_construction;
CREATE VIEW voa_vector AS
SELECT v.id AS voa_id, r.vector_id AS vector_id, r.row_map AS row_map
FROM voa v JOIN realization r ON r.construction_id = v.primary_construction;

-- ---------------------------------------------------------------- retired labels (schema 5)
-- Labels are append-only: a label that was given out and whose row is gone stays here and is never given out again
-- (the merge numbers new rows after the largest label, live or retired; the triggers below).
-- Schema 8: a VOA label is retired when its VOA row is merged into another VOA (the two were found to be one VOA):
-- replaced_by is that VOA, so old links redirect, and the constructions of the retired row are constructions of it.
CREATE TABLE retired_label (
    label       TEXT PRIMARY KEY,         -- the label, e.g. "V5o2.1"
    kind        TEXT NOT NULL CHECK (kind IN ('voa', 'vector')),   -- the table it was in. Since schema 7 only 'voa'
                                          -- (vector labels are retired as retired_range rows)
    replaced_by TEXT REFERENCES voa(label),
                                          -- the VOA the row was merged into: always a live label (chains are
                                          -- re-pointed; a foreign key since schema 8); NULL: nothing replaces it
    content_key TEXT NOT NULL,            -- the content key of the construction the row had. With replaced_by: that
                                          -- construction is a row of `construction` again (schema 8) and belongs to
                                          -- the VOA replaced_by
    reason      TEXT NOT NULL,            -- why the row went; plain text
    retired_at  TEXT NOT NULL             -- ISO date and time
);
CREATE TRIGGER retired_label_not_live BEFORE INSERT ON retired_label
WHEN NEW.kind = 'voa' AND EXISTS (SELECT 1 FROM voa WHERE label = NEW.label)
BEGIN
    SELECT RAISE(ABORT, 'retired_label: the label is a live VOA');
END;
CREATE TRIGGER voa_label_never_reused BEFORE INSERT ON voa
WHEN EXISTS (SELECT 1 FROM retired_label WHERE label = NEW.label AND kind = 'voa')
BEGIN
    SELECT RAISE(ABORT, 'voa: the label is retired; labels are never given out again');
END;
-- ... and the same through the other paths. A label names its VOA for good: the id and the label of a VOA never
-- change (so no UPDATE gives a VOA a retired label, or another VOA's), and a VOA is never replaced (INSERT OR REPLACE
-- with an id or a label that is live would delete that VOA silently).
CREATE TRIGGER voa_label_fixed BEFORE UPDATE OF id, label ON voa
WHEN NEW.id IS NOT OLD.id OR NEW.label IS NOT OLD.label
BEGIN
    SELECT RAISE(ABORT, 'voa: the id and the label of a VOA never change; labels are append-only');
END;
CREATE TRIGGER voa_not_replaced BEFORE INSERT ON voa
WHEN EXISTS (SELECT 1 FROM voa WHERE id = NEW.id OR label = NEW.label)
BEGIN
    SELECT RAISE(ABORT, 'voa: a VOA with this id or label is stored; a VOA is never replaced');
END;
-- a retired label stays what it is: its label and kind never change (replaced_by is re-pointed when the VOA it names
-- is merged into another, and the reason can be completed), and the row is never replaced
CREATE TRIGGER retired_label_fixed BEFORE UPDATE OF label, kind ON retired_label
WHEN NEW.label IS NOT OLD.label OR NEW.kind IS NOT OLD.kind
BEGIN
    SELECT RAISE(ABORT, 'retired_label: the label and the kind of a retired label never change');
END;
CREATE TRIGGER retired_label_not_replaced BEFORE INSERT ON retired_label
WHEN EXISTS (SELECT 1 FROM retired_label WHERE label = NEW.label)
BEGIN
    SELECT RAISE(ABORT, 'retired_label: the label is retired already; a retired label is never replaced');
END;

-- schema 7: retired vector labels as ranges <space>.<first> .. <space>.<last> with one reason and one time
CREATE TABLE retired_reason (
    id   INTEGER PRIMARY KEY,
    text TEXT NOT NULL UNIQUE
);

CREATE TABLE retired_range (
    space_id   INTEGER NOT NULL REFERENCES character_space(id),
    first      INTEGER NOT NULL CHECK (first >= 1),
    last       INTEGER NOT NULL CHECK (last >= first),
    reason_id  INTEGER NOT NULL REFERENCES retired_reason(id),
    retired_at TEXT NOT NULL,             -- ISO date and time
    PRIMARY KEY (space_id, first)
) WITHOUT ROWID;

CREATE INDEX character_space_md ON character_space(md_id);
CREATE INDEX character_vector_space ON character_vector(space_id);
CREATE INDEX realization_vector ON realization(vector_id);
CREATE INDEX vector_relation_vector ON vector_relation(vector_id);
CREATE INDEX vector_relation_member_voa ON vector_relation_member(voa_id);
CREATE INDEX pending_construction_vector ON pending_construction(vector_id);
CREATE INDEX md_realization_md ON md_realization(md_id);
CREATE INDEX md_condensable_algebra_md ON md_condensable_algebra(md_id);
CREATE INDEX retired_label_key ON retired_label(kind, content_key);

INSERT INTO meta (key, value) VALUES ('schema_version', '8');  -- 2: character_vector.orbit_size;
                                                               -- 3: counted spaces, character_space.candidate_count
                                                               -- 4: VOA names and families by doc/voa-names.md
                                                               --    (voa.name_tex nullable, voa.family checked)
                                                               -- 5: retired_label (labels are append-only)
                                                               -- 6: admissible counts, candidate_count = orbits
                                                               --    after Lemma G, candidate_state
                                                               -- 7: open candidates in candidates.db (blocks),
                                                               --    retired vector labels as ranges, label_high,
                                                               --    candidate_source, viable_count, viable_count_proved
                                                               -- 8: voa = one VOA, construction, realization (was
                                                               --    voa_realization), identity, vector_relation,
                                                               --    voa_invariant, pending_construction
