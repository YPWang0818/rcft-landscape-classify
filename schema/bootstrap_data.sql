-- bootstrap_data.db: the per-machine working database of the modules (doc/db-schema.md).
-- Only what modules exchange; numerics and timings go to the logs. Exact values as in rcft.sql.
-- Every write of a leased row is fenced: WHERE id = ? AND lease_owner = ? AND lease_epoch = ?.

PRAGMA journal_mode = WAL;
PRAGMA foreign_keys = ON;

CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT NOT NULL);   -- schema_version, host, code_version

CREATE TABLE mtc (                          -- the modular data assigned to this host (from db/mtc.json)
    id INTEGER PRIMARY KEY,
    content_key TEXT NOT NULL UNIQUE,
    atlas_id TEXT NOT NULL,
    rank INTEGER NOT NULL,
    conductor INTEGER NOT NULL,
    c_mod8 TEXT NOT NULL,
    h TEXT NOT NULL,                        -- JSON, canonical order
    s_hat TEXT NOT NULL,                    -- JSON, canonical order
    dual TEXT NOT NULL,
    fusion TEXT NOT NULL,                   -- JSON sparse [i, j, k, n], i <= j
    automorphisms TEXT,                     -- JSON (canonical) or NULL when |Aut| > 5040
    lagrangian TEXT                         -- JSON [[n_a per canonical label], ...]: the Atlas Lagrangian algebras that are
                                            -- certain (a condensate of rank 1, flagged guaranteed); validated exactly at use
);

CREATE TABLE target (                       -- one (MTC, c) bootstrap target
    id INTEGER PRIMARY KEY,
    content_key TEXT NOT NULL UNIQUE,       -- sha256(mtc content key, c)
    mtc_id INTEGER NOT NULL REFERENCES mtc(id),
    c TEXT NOT NULL,
    priority INTEGER NOT NULL DEFAULT 0,
    UNIQUE (mtc_id, c)
);

CREATE TABLE job (                          -- queue mode (rh-polar-char-sdp, polar-char-sdp)
    id INTEGER PRIMARY KEY,
    module TEXT NOT NULL,
    target_id INTEGER NOT NULL REFERENCES target(id),
    params TEXT NOT NULL DEFAULT '{}',      -- JSON overrides of the module defaults
    state TEXT NOT NULL CHECK (state IN ('queued', 'running', 'done', 'failed', 'incomplete')),
    queue_pos INTEGER NOT NULL,             -- claim the lowest; a budget yield moves the job to max + 1
    rounds INTEGER NOT NULL DEFAULT 0,      -- budget yields so far
    attempts INTEGER NOT NULL DEFAULT 0,    -- crashes / expired leases so far
    budget_s INTEGER NOT NULL,
    lease_owner TEXT,                       -- worker (container) name while running
    lease_epoch INTEGER NOT NULL DEFAULT 0, -- incremented at every claim (fencing token)
    lease_until INTEGER,                    -- unix seconds; heartbeats extend it
    checkpoint TEXT,                        -- path of the latest checkpoint (on the host volume)
    created_at INTEGER NOT NULL,
    started_at INTEGER,
    updated_at INTEGER NOT NULL,
    finished_at INTEGER,
    error TEXT,
    code_version TEXT,
    UNIQUE (module, target_id)
);
CREATE INDEX job_claim ON job(state, queue_pos);

CREATE TABLE result (                       -- one finished (or yielded-final) bootstrap of a target
    id INTEGER PRIMARY KEY,
    target_id INTEGER NOT NULL REFERENCES target(id),
    method TEXT NOT NULL CHECK (method IN ('rh', 'polar-sdp')),
    algo_version INTEGER NOT NULL,
    complete INTEGER NOT NULL,              -- 0/1: every admissible vector of the window is listed
    lambda TEXT,                            -- JSON (NULL when no bijective exponent was found)
    chi TEXT,
    resonant TEXT,                          -- JSON [[n, i, j, "p/q"], ...] (Xi is not fixed by (lambda, chi) there)
    a_to_p TEXT,
    principal TEXT,
    constraints TEXT,                       -- JSON HNF of the vanishing constraints
    params_hash TEXT NOT NULL,
    job_id INTEGER REFERENCES job(id),
    finished_at INTEGER NOT NULL,
    UNIQUE (target_id, method, algo_version)
);

CREATE TABLE vector (                       -- one candidate character vector
    id INTEGER PRIMARY KEY,
    result_id INTEGER NOT NULL REFERENCES result(id),
    content_key TEXT NOT NULL,              -- sha256(target content key, a)
    a TEXT NOT NULL,                        -- JSON integer vector
    -- scan-mode stages: status pending | done | deferred | failed, output JSON, algo_version, input hash
    mlde_status TEXT NOT NULL DEFAULT 'pending', mlde_output TEXT, mlde_version INTEGER, mlde_input TEXT,
    excl_status TEXT NOT NULL DEFAULT 'pending', excl_output TEXT, excl_version INTEGER, excl_input TEXT,
    ident_status TEXT NOT NULL DEFAULT 'pending', ident_output TEXT, ident_version INTEGER, ident_input TEXT,
    verdict TEXT NOT NULL DEFAULT 'pending' CHECK (verdict IN ('pending', 'consistent', 'excluded')),
    flags TEXT,                             -- JSON e.g. ["s_check_failed"]
    lease_owner TEXT,
    lease_epoch INTEGER NOT NULL DEFAULT 0,
    lease_until INTEGER,
    deferrals INTEGER NOT NULL DEFAULT 0,
    orbit_size INTEGER NOT NULL DEFAULT 1,  -- vectors in the Aut orbit this row represents (smallest a; schema 3)
    UNIQUE (result_id, content_key)
);
CREATE INDEX vector_mlde ON vector(mlde_status);
CREATE INDEX vector_excl ON vector(excl_status);
CREATE INDEX vector_ident ON vector(ident_status);
CREATE INDEX vector_result ON vector(result_id, id);  -- the scan leases are per result
-- Schema 4: the items a scan stage must work on, found without walking the finished rows of a result
-- (lib/engine/scan.hpp). <p>_todo: pending items, keyed by the upstream stage's status, with lease_until so that the
-- lease is answered from the index alone; <p>_deferred; <p>_input: the finished items by input hash (stale ones).
CREATE INDEX vector_mlde_todo ON vector(result_id, id, lease_until) WHERE mlde_status = 'pending';
CREATE INDEX vector_excl_todo ON vector(result_id, mlde_status, id, lease_until) WHERE excl_status = 'pending';
CREATE INDEX vector_ident_todo ON vector(result_id, excl_status, id, lease_until) WHERE ident_status = 'pending';
CREATE INDEX vector_mlde_deferred ON vector(result_id, id) WHERE mlde_status = 'deferred';
CREATE INDEX vector_excl_deferred ON vector(result_id, id) WHERE excl_status = 'deferred';
CREATE INDEX vector_ident_deferred ON vector(result_id, id) WHERE ident_status = 'deferred';
CREATE INDEX vector_mlde_input ON vector(result_id, mlde_input) WHERE mlde_status IN ('done', 'failed');
CREATE INDEX vector_excl_input ON vector(result_id, excl_input) WHERE excl_status IN ('done', 'failed');
CREATE INDEX vector_ident_input ON vector(result_id, ident_input) WHERE ident_status IN ('done', 'failed');

INSERT INTO meta (key, value) VALUES ('schema_version', '4');  -- 2: mtc.lagrangian; 3: vector.orbit_size; 4: the scan indexes
