-- archive.db: the archive beside rcft.db (doc/db-schema.md). Excluded vectors with their certificates, the Xi
-- certificates, the certified RH boxes, provenance, the merge log and conflicts. rcft.db does not need it to be read.

CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);

-- schema 3: excluded vectors as block sets (doc/candidate-blocks.md), one test per set, with the
-- certificate of every point. Replaces the per-row table excluded_vector of schemas 1-2 (converted, then dropped).
CREATE TABLE reason (
    id   INTEGER PRIMARY KEY,
    text TEXT NOT NULL UNIQUE
);

CREATE TABLE excluded_set (
    id INTEGER PRIMARY KEY,
    space_key TEXT NOT NULL,               -- character_space content key
    test TEXT NOT NULL,                    -- modularity | gluing | current-algebra | second-moment | lagrangian | lemma-g |
                                           -- ... (the name of the test or of the source of the exclusion)
    reason_id INTEGER REFERENCES reason(id),  -- the reason shared by every point; NULL: per point, in the certificates
    d INTEGER NOT NULL CHECK (d >= 0),     -- coordinates of a
    orbits INTEGER NOT NULL CHECK (orbits >= 0),
    codec TEXT NOT NULL,
    blocks INTEGER NOT NULL,
    blocks_sha256 TEXT NOT NULL,           -- as cand_set.blocks_sha256 (of the point data)
    algo_version INTEGER,
    host TEXT, job_ref TEXT,
    excluded_at INTEGER NOT NULL,          -- unix time of the exclusion (the latest, for a converted set)
    provenance TEXT NOT NULL DEFAULT '{}', -- JSON
    UNIQUE (space_key, test, job_ref, excluded_at)
);

CREATE TABLE excluded_block (
    set_id INTEGER NOT NULL REFERENCES excluded_set(id),
    block INTEGER NOT NULL,
    first INTEGER NOT NULL,
    points INTEGER NOT NULL,
    rows INTEGER NOT NULL,
    width INTEGER NOT NULL CHECK (width IN (2, 4, 8)),
    first_row TEXT NOT NULL,               -- JSON [a_1..a_d, n] of the first row
    data BLOB NOT NULL,                    -- the points, as cand_block.data
    certificates BLOB NOT NULL,            -- per point in point order one JSON line {"reason", "certificate",
                                           -- "algo_version", "host", "job_ref", "excluded_at"} (members equal to the
                                           -- set's are left out), compressed with the set's codec
    certificates_bytes INTEGER NOT NULL,   -- uncompressed size of certificates
    PRIMARY KEY (set_id, block)
) WITHOUT ROWID;

CREATE INDEX excluded_set_space ON excluded_set(space_key);

CREATE TABLE xi_certificate (
    space_key TEXT PRIMARY KEY,
    certificate TEXT NOT NULL,             -- JSON: Arb residual bound with tail bound, points, precision
    rigid INTEGER NOT NULL,                -- 0/1: rank <= 5 (rho pinned by the local data)
    created_at INTEGER NOT NULL
);

CREATE TABLE rh_box (                      -- schema 2: the certified box of an RH search. With the
                                           -- datum and c it regenerates the vector list of the space exactly
                                           -- (voa-admin rh run --box)
    space_key TEXT NOT NULL,               -- character_space content key (= the host target's content key)
    host TEXT NOT NULL,
    job_ref TEXT NOT NULL,                 -- <host>:job/<id>
    box TEXT NOT NULL,                     -- JSON [[row, t, lo, hi], ...] over the character-space coordinates
                                           -- (hi null: unbounded); []: the space has no free coordinate
    params_hash TEXT, code_version TEXT,
    archived_at INTEGER NOT NULL,
    PRIMARY KEY (space_key, host)
);

CREATE TABLE provenance (
    object_kind TEXT NOT NULL,             -- space | vector | voa | set (schema 3: a block set, content_key =
                                           -- "<space key>/<population>")
    content_key TEXT NOT NULL,
    host TEXT, job_ref TEXT, method TEXT,
    algo_versions TEXT,                    -- JSON {module: version}
    params_hash TEXT, code_version TEXT,
    merged_at INTEGER NOT NULL,
    PRIMARY KEY (object_kind, content_key, merged_at)
);

CREATE TABLE merge_log (
    id INTEGER PRIMARY KEY,
    started_at INTEGER NOT NULL, finished_at INTEGER,
    host TEXT, snapshot TEXT,              -- path of the merged snapshot
    added TEXT, updated TEXT, deleted TEXT, -- JSON counts / keys
    notes TEXT
);

CREATE TABLE conflict (
    content_key TEXT NOT NULL,
    hosts TEXT NOT NULL,                   -- JSON
    detail TEXT NOT NULL,
    seen_at INTEGER NOT NULL,
    resolved_at INTEGER,
    PRIMARY KEY (content_key, seen_at)
);

INSERT INTO meta (key, value) VALUES ('schema_version', '4');  -- 2: rh_box; 3: excluded sets in blocks;
                                                                -- 4: an unused table of 1-3 removed
