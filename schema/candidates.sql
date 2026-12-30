-- candidates.db (with schema 7 of rcft.db): the open candidate vectors of every character space, as
-- compressed blocks (doc/candidate-blocks.md). rcft.db keeps the spaces, their counts and the identified / classified
-- vectors; this file keeps the sets of points. Both are written under the merge lock of db/.merge.lock.
-- Exact values only. A set is identified by (space_key, population); space_key = character_space.content_key.

CREATE TABLE meta (
    key   TEXT PRIMARY KEY,      -- schema_version (1), kind ('candidates'), updated_at
    value TEXT NOT NULL
);

CREATE TABLE cand_set (
    id INTEGER PRIMARY KEY,
    space_key TEXT NOT NULL,              -- character_space.content_key of rcft.db
    population TEXT NOT NULL CHECK (population IN ('candidates', 'viable')),
                                          -- candidates: every candidate (the survivors of the pipeline, or an
                                          -- imported set); viable: the candidates that glue with every known partner
                                          -- and pass the commutant test (the class of the paper)
    same_as TEXT CHECK (same_as IS NULL OR same_as = 'candidates'),
                                          -- 'candidates': this set IS the space's candidate set (no blocks of its own;
                                          -- e.g. a viable set where no partner excludes anything)
    source TEXT NOT NULL,                 -- where the points come from: 'pipeline' (the bootstrap and its tests) |
                                          -- the name of an imported set | ...; a viable set takes its candidate set's
    d INTEGER NOT NULL CHECK (d >= 0),    -- number of coordinates a (len of a_to_p coords); 0: no blocks
    orbits INTEGER NOT NULL CHECK (orbits >= 0),      -- points of the set = Aut orbits (one representative each)
    one_by_one INTEGER CHECK (one_by_one IS NULL OR one_by_one >= orbits),
                                          -- the orbits' members counted one by one (sum of orbit sizes)
    codec TEXT NOT NULL,                  -- of every block of the set: 'zstd' | 'zstd:N' | 'bz2'
    blocks INTEGER NOT NULL,
    blocks_sha256 TEXT NOT NULL,          -- sha256 of the concatenated sha256 hex digests of the blocks' data, in order
    provenance TEXT NOT NULL,             -- JSON: inputs (sha256 of files), tool and version, host, made_at
    made_at TEXT NOT NULL,                -- ISO time
    UNIQUE (space_key, population)
);

CREATE TABLE cand_block (
    set_id INTEGER NOT NULL REFERENCES cand_set(id),
    block INTEGER NOT NULL,               -- 0, 1, 2, ...
    first INTEGER NOT NULL,               -- points of the set before this block
    points INTEGER NOT NULL,
    rows INTEGER NOT NULL,
    width INTEGER NOT NULL CHECK (width IN (2, 4, 8)),
    first_row TEXT NOT NULL,              -- JSON [a_1..a_d, n] of the first row (binary search)
    data BLOB NOT NULL,                   -- codec of (d + 1) columns a_1..a_d, n; first value then differences
    PRIMARY KEY (set_id, block)
) WITHOUT ROWID;

INSERT INTO meta (key, value) VALUES ('schema_version', '2');  -- 2: populations candidates / viable, same_as
