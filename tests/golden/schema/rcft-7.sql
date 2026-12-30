-- rcft.db at schema 7, as version 1.0 of this repository creates it (schema/rcft.sql of v1.0): kept for the tests of the
-- migration to schema 8 (scripts/migrate-schema8.py, voa-admin rcft migrate-voas, scripts/compare-schema7-8.py).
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

-- ---------------------------------------------------------------- VOAs
CREATE TABLE voa (
    id INTEGER PRIMARY KEY,
    label TEXT NOT NULL UNIQUE,           -- V<c slug>.<n>
    content_key TEXT NOT NULL UNIQUE,     -- sha256 of the canonical construction spec
    name TEXT NOT NULL,                   -- doc/voa-names.md: a name of the guide's grammar, computed from the
                                          -- construction (lib/charlib/naming), or, when name_tex is NULL, a pure-text
                                          -- description of a construction the grammar does not cover yet
    name_tex TEXT,                        -- the TeX form of name (KaTeX and LaTeX); NULL for a described VOA (schema 4)
    c TEXT NOT NULL,
    family TEXT NOT NULL CHECK (family IN ('holomorphic', 'exotic', 'minimal', 'minimal-D', 'minimal-E', 'affine',
                                           'affine-ext', 'lattice', 'parafermion', 'product', 'extension', 'orbifold',
                                           'commutant')),
                                          -- the outermost step of the construction (schema 4; doc/voa-names.md)
    construction TEXT NOT NULL,           -- JSON canonical charlib spec
    reference TEXT                        -- literature, and the remarks the names held before schema 4 (V_1,
                                          -- Schellekens' number, an earlier description); plain text
);

CREATE TABLE voa_realization (
    voa_id INTEGER NOT NULL REFERENCES voa(id),
    vector_id INTEGER NOT NULL REFERENCES character_vector(id),
    row_map TEXT NOT NULL,                -- JSON: module of the VOA -> canonical primary
    PRIMARY KEY (voa_id, vector_id)
);

-- ---------------------------------------------------------------- retired labels (schema 5)
-- Labels are append-only: a label that was given out and whose row is gone stays here and is never given out again
-- (the merge numbers new rows after the largest label, live or retired).
CREATE TABLE retired_label (
    label       TEXT PRIMARY KEY,         -- the label, e.g. "V5o2.1" or "9.24.a.7.8"
    kind        TEXT NOT NULL CHECK (kind IN ('voa', 'vector')),   -- the table it was in: voa, character_vector
                                          -- (schema 7: vector labels are retired as retired_range rows instead)
    replaced_by TEXT,                     -- the label that stands for the object now: the VOA the row was merged into,
                                          -- the orbit representative of a removed vector; NULL: nothing replaces it
    content_key TEXT NOT NULL,            -- the content key the row had. For a VOA with replaced_by: a construction with
                                          -- this key is the VOA replaced_by, and the merge never stores it again
    reason      TEXT NOT NULL,            -- why the row went; plain text
    retired_at  TEXT NOT NULL             -- ISO date and time
);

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
CREATE INDEX voa_realization_vector ON voa_realization(vector_id);
CREATE INDEX md_realization_md ON md_realization(md_id);
CREATE INDEX md_condensable_algebra_md ON md_condensable_algebra(md_id);
CREATE INDEX retired_label_key ON retired_label(kind, content_key);

INSERT INTO meta (key, value) VALUES ('schema_version', '7');  -- 2: character_vector.orbit_size;
                                                               -- 3: counted spaces, character_space.candidate_count
                                                               -- 4: VOA names and families by doc/voa-names.md
                                                               --    (voa.name_tex nullable, voa.family checked)
                                                               -- 5: retired_label (labels are append-only)
                                                               -- 6: admissible counts, candidate_count = orbits
                                                               --    after Lemma G, candidate_state
                                                               -- 7: open candidates in candidates.db (blocks),
                                                               --    retired vector labels as ranges, label_high,
                                                               --    candidate_source, viable_count, viable_count_proved
