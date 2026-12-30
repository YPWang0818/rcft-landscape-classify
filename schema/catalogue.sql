-- catalogue.db: the known theories, read-only for the modules (doc/db-schema.md). Built by voa-admin catalogue
-- from charlib (series families, the N_P = 1 classification, the catalogue models of data/charlib) plus every VOA
-- of rcft.db. Shipped in rollback-journal mode under a versioned file name and opened immutable.

PRAGMA journal_mode = DELETE;

CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);   -- schema_version, catalogue_version, built_at

CREATE TABLE theory (
    id INTEGER PRIMARY KEY,
    content_key TEXT NOT NULL UNIQUE,      -- sha256 of the canonical charlib spec
    name TEXT NOT NULL,
    name_tex TEXT,
    c TEXT NOT NULL,
    family TEXT NOT NULL,
    spec TEXT NOT NULL,                    -- JSON canonical charlib spec
    md_content_key TEXT,                   -- its modular data (NULL if not an in-scope Atlas datum)
    row_map TEXT,                          -- JSON module -> canonical primary of that datum
    n_modules INTEGER NOT NULL,
    depth INTEGER NOT NULL,                -- coefficients stored per module (D_cat)
    source TEXT NOT NULL,                  -- 'native' (built by lib/charlib) | 'series:<source>' (series of a
                                           -- --series fixture; '<prefix>:<id>' in older catalogues)
    same_characters_as INTEGER REFERENCES theory(id)  -- an earlier theory with identical c and characters
                                           -- (not necessarily the same VOA: V_E8^2 and V_D16+)
);
CREATE INDEX theory_md ON theory(md_content_key);
CREATE INDEX theory_c ON theory(c);

CREATE TABLE module_character (
    theory_id INTEGER NOT NULL REFERENCES theory(id),
    module INTEGER NOT NULL,
    h TEXT NOT NULL,                       -- true conformal weight (rational)
    series TEXT NOT NULL,                  -- JSON exact integers (decimal strings when large)
    PRIMARY KEY (theory_id, module)
);

-- The modular data the theories realise (normalised db/mtc.json records: rank, N, c_mod8, h, S in canonical
-- order, n_selfdual, n_pairs, dual, atlas_id), so the modules can compute product data for partner lookup.
CREATE TABLE modular_datum (
    content_key TEXT PRIMARY KEY,
    atlas_id TEXT,
    rank INTEGER NOT NULL,
    record TEXT NOT NULL
);

INSERT INTO meta (key, value) VALUES ('schema_version', '1');
