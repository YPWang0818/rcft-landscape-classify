"""Helpers of the schema-8 tests: a small rcft.db with VOAs, constructions and relations (not a test file).

The vectors are made up: real constructions are put on one vector by hand, so only the bookkeeping is tested, never
mathematics. Any number of VOAs per vector and of constructions per VOA; exactly one vector per VOA."""
import hashlib
import json
import os
import pathlib
import sqlite3
import subprocess

ROOT = pathlib.Path(__file__).resolve().parents[2]
ADMIN = pathlib.Path(os.environ.get("VOA_ADMIN", ROOT / "build" / "release" / "bin" / "voa-admin"))

A11 = {"kind": "affine", "g": "A1", "k": 1}
SCE_A11 = {"kind": "c8", "recipe": {"kind": "sce", "blocks": ["A1,1"], "generators": []}}  # A1,1 again, by construction
U1_2 = {"kind": "c8", "recipe": {"kind": "sce", "blocks": ["U1(2)"], "generators": []}}    # A1,1 by the identity lattice-u1-2-a1
G21 = {"kind": "affine", "g": "G2", "k": 1}
F41 = {"kind": "affine", "g": "F4", "k": 1}
holo = lambda v1: {"kind": "holomorphic", "c": 24, "V1": v1}
# ten of Schellekens' list (each with its V_1): VOAs for made-up vectors with three and with seven VOAs
V1S = ["A1,4^12", "D4,12 A2,6", "C4,10", "A2,3^6", "A3,4^3 A1,2", "A4,5^2", "A1,2^16", "A1,1^24", "A2,1^12", "A3,1^8"]
H = [holo(v) for v in V1S]


def canon(spec):
    """the stored form of a spec: with "charlib": 1 (charlib::canonical_spec), keys sorted, compact"""
    return json.dumps({**spec, "charlib": 1}, sort_keys=True, separators=(",", ":"))


def key_of(spec):
    """the content key of a construction: the sha256 of its stored spec"""
    return hashlib.sha256(canon(spec).encode()).hexdigest()


def admin(*args, input=None, ok=(0,)):
    r = subprocess.run([str(ADMIN), *map(str, args)], input=input, capture_output=True, text=True)
    assert r.returncode in ok, (args, r.returncode, r.stderr[-800:])
    return r


def names_of(specs, rcft=None):
    cmd = ["charlib", "names"] + (["--rcft", rcft] if rcft else [])
    return json.loads(admin(*cmd, input=json.dumps([{"key": i, "spec": s} for i, s in enumerate(specs)])).stdout)["names"]


def empty(path, c="24"):
    """an rcft.db 8 with one datum, one space and the identities built into voa-admin"""
    con = sqlite3.connect(path)
    con.executescript((ROOT / "schema" / "rcft.sql").read_text())
    con.execute("INSERT INTO modular_data (id, label, content_key, rank, conductor, c_mod8, h, s_hat, dual, n_selfdual, n_pairs) "
                "VALUES (1, '1.1.a', 'md', 1, 1, '0', '[\"0\"]', '[[{\"N\":1,\"c\":[\"1\"]}]]', '[0]', 0, 0)")
    con.execute("INSERT INTO character_space (id, label, content_key, md_id, c, lambda, chi, a_to_p, principal, completeness) "
                "VALUES (1, '1.1.a.24', 'sp', 1, ?, '[]', '[]', '[]', '[]', 'partial')", (c,))
    con.commit()
    con.close()
    admin("rcft", "identities", "--rcft", path, "--record")


def add_vector(con, label):
    return con.execute("INSERT INTO character_vector (label, content_key, space_id, a, status) VALUES (?, ?, 1, ?, 'identified')",
                       (label, "key-" + label, json.dumps([label]))).lastrowid


def add_voa(con, vector_id, label, constructions, c="24", row_map="[0]"):
    """constructions: [spec | (spec, how, reason, [identity ids]) | (spec, how, reason, [identity ids], same_as)]; the
    first is the defining and primary one. same_as: the position (in this list) of the construction of the VOA that
    `how` links this one to; the defining one (0) when it is left out. Returns the VOA id."""
    cons = [x if isinstance(x, tuple) else (x, None, None, []) for x in constructions]
    cons = [x if len(x) == 5 else (*x, 0) for x in cons]
    named = names_of([x[0] for x in cons])
    vid = con.execute("INSERT INTO voa (label, c, primary_construction) VALUES (?, ?, 0)", (label, c)).lastrowid
    cids = []
    for i, ((spec, how, reason, ids, same_as), n) in enumerate(zip(cons, named)):
        cid = con.execute("INSERT INTO construction (content_key, spec, name, name_tex, family, current_group, voa_id, how, reason, same_as) "
                          "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                          (key_of(spec), canon(spec), n["name"], n["name_tex"], n["family"],
                           n["current_group"], vid, "defining" if i == 0 else how, reason, None if i == 0 else cids[same_as])).lastrowid
        cids.append(cid)
        if i == 0:
            con.execute("UPDATE voa SET primary_construction = ? WHERE id = ?", (cid, vid))
        for ident in ids:
            con.execute("INSERT INTO construction_identity (construction_id, identity_id) VALUES (?, ?)", (cid, ident))
        con.execute("INSERT INTO realization (construction_id, vector_id, row_map) VALUES (?, ?, ?)", (cid, vector_id, row_map))
    return vid


def relate(con, vector_id, voa_ids, status="different", v1=None, reference="Schellekens' list"):
    """one relation over any number of VOAs of a vector; v1: {VOA id: V_1} written as invariants"""
    rid = con.execute("INSERT INTO vector_relation (vector_id, status, evidence_kind, evidence, reference, decided_by, decided_at) "
                      "VALUES (?, ?, ?, ?, ?, 'test', '2000-01-30')",
                      (vector_id, status, *((("v1" if v1 else "text"), "V_1", reference) if status == "different" else (None, None, None)))).lastrowid
    for v in voa_ids:
        con.execute("INSERT INTO vector_relation_member (relation_id, voa_id) VALUES (?, ?)", (rid, v))
    for v, x in (v1 or {}).items():
        con.execute("INSERT OR REPLACE INTO voa_invariant (voa_id, kind, value, source) VALUES (?, 'v1', ?, 'test')", (v, x))
    return rid


def database(path, vectors):
    """{vector label: [(VOA label, [constructions][, row map]), ...]} -> ({VOA label: id}, {vector label: id})"""
    empty(path)
    con = sqlite3.connect(path)
    con.execute("PRAGMA foreign_keys = ON")
    voa, vec = {}, {}
    with con:
        for vl, voas in vectors.items():
            vec[vl] = add_vector(con, vl)
            for label, cons, *rm in voas:
                voa[label] = add_voa(con, vec[vl], label, cons, row_map=rm[0] if rm else "[0]")
    con.close()
    return voa, vec


def check(path, *extra):
    """(exit code, report) of voa-admin rcft same-characters"""
    r = admin("rcft", "same-characters", "--rcft", path, *extra, ok=(0, 1))
    return r.returncode, json.loads(r.stdout)
