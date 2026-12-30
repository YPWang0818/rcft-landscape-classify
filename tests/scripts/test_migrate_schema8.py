"""rcft.db 7 -> 8 (`voa-admin rcft migrate-voas`, scripts/migrate-schema8.py, scripts/compare-schema7-8.py) on a small
schema-7 database (tests/golden/schema/rcft-7.sql is the schema version 1.0 wrote) with an archive.db that holds the
constructions schema 7 kept only there: a row retired as stored twice, a seed alternative with the form of a stored
row, and one that nothing identifies with a stored row. Made-up vectors: only the bookkeeping is tested."""
import hashlib
import json
import pathlib
import sqlite3
import subprocess
import sys

import pytest

from schema8_util import A11, ADMIN, H, ROOT, SCE_A11, U1_2, V1S, admin, canon, check, key_of, names_of

pytestmark = pytest.mark.skipif(not ADMIN.exists(), reason="needs build/release/bin/voa-admin")
E8E8 = {"kind": "holomorphic", "c": 16, "V1": "E8,1^2"}
D16P = {"kind": "holomorphic", "c": 16, "V1": "D16,1"}
E8E8_PRODUCT = {"kind": "product", "factors": [E8E8]}  # V_E8^2 again, by construction
compact = lambda x: json.dumps(x, sort_keys=True, separators=(",", ":"))
ROWS = {"a": [("V1.1", A11, "[0,1]"), ("V1.2", U1_2, "[0,1]")],       # one VOA by the identity lattice-u1-2-a1
        "w": [("V24.1", H[0], "[0]"), ("V24.2", H[1], "[0]"), ("V24.3", H[2], "[0]")],  # three VOAs, different by the record
        "e": [("V16.1", E8E8, "[0]")]}


def schema7(tmp_path):
    tmp_path.mkdir(parents=True, exist_ok=True)
    rcft, archive = str(tmp_path / "rcft.db"), str(tmp_path / "archive.db")
    c = sqlite3.connect(rcft)
    c.executescript((ROOT / "tests" / "golden" / "schema" / "rcft-7.sql").read_text())
    c.execute("INSERT INTO modular_data (id, label, content_key, rank, conductor, c_mod8, h, s_hat, dual, n_selfdual, n_pairs) "
              "VALUES (1, '1.1.a', 'md', 1, 1, '0', '[\"0\"]', '[[{\"N\":1,\"c\":[\"1\"]}]]', '[0]', 0, 0)")
    c.execute("INSERT INTO character_space (id, label, content_key, md_id, c, lambda, chi, a_to_p, principal, completeness) "
              "VALUES (1, '1.1.a.24', 'sp', 1, '24', '[]', '[]', '[]', '[]', 'partial')")
    specs = [s for rows in ROWS.values() for _, s, _ in rows]
    named = dict(zip(map(key_of, specs), names_of(specs)))
    n = 0
    for i, (vl, rows) in enumerate(ROWS.items(), 1):
        c.execute("INSERT INTO character_vector (id, label, content_key, space_id, a, status) VALUES (?, ?, ?, 1, ?, 'identified')",
                  (i, vl, "key-" + vl, f"[{i}]"))
        for label, spec, rm in rows:
            n += 1
            x = named[key_of(spec)]
            c.execute("INSERT INTO voa (id, label, content_key, name, name_tex, c, family, construction, reference) VALUES (?, ?, ?, ?, ?, '24', ?, ?, ?)",
                      (n, label, key_of(spec), x["name"], x["name_tex"], x["family"], canon(spec), "a reference" if label == "V1.2" else None))
            c.execute("INSERT INTO voa_realization (voa_id, vector_id, row_map) VALUES (?, ?, ?)", (n, i, rm))
    c.execute("INSERT INTO retired_label (label, kind, replaced_by, content_key, reason, retired_at) VALUES "
              "('V1.5', 'voa', 'V1.2', ?, 'stored twice: one construction with V1.2', '2000-01-10T10:00:00')", (key_of(SCE_A11),))
    c.commit()
    c.close()
    admin("db", "init", "--kind", "archive", "--path", archive)
    a = sqlite3.connect(archive)
    prov = "INSERT INTO provenance (object_kind, content_key, host, job_ref, method, algo_versions, params_hash, code_version, merged_at) VALUES ('construction', ?, 'local', ?, ?, ?, '', '', ?)"
    a.execute(prov, (key_of(SCE_A11), "merge:stored-twice", "stored-twice", compact(
        {"same_voa_as": key_of(U1_2), "label": "V1.5", "replaced_by": "V1.2", "construction": SCE_A11, "name": "A1,1", "family": "affine",
         "row_maps": {"a": [0, 1]}, "same_construction": True}), 1765360800))
    a.execute(prov, (key_of(E8E8_PRODUCT), "seed:catalogue", "seed", compact({"same_voa_as": key_of(E8E8), "construction": E8E8_PRODUCT, "name": "V_E8^2"}), 1767000000))
    a.execute(prov, (key_of(D16P), "seed:catalogue", "seed", compact({"same_voa_as": key_of(E8E8), "construction": D16P, "name": "V_D16+"}), 1767000001))
    a.commit()
    a.close()
    return rcft, archive


def decisions(tmp_path):
    f = tmp_path / "decisions.json"
    f.write_text(json.dumps({"kind": "same-characters", "decided_by": "test", "decided_at": "2000-01-30", "vectors": [
        {"vector": "w", "vector_key": "key-w", "voas": [{"id": f"H{i}", "v1": V1S[i], "rows": [{"label": f"V24.{i + 1}", "key": key_of(H[i])}]} for i in range(3)],
         "relations": [{"voas": ["H0", "H1", "H2"], "status": "different", "evidence": {"kind": "v1", "text": "V_1"}, "reference": "Schellekens' list"}]}]}))
    return str(f)


def migrate(rcft, archive, *extra, ok=(0,)):
    r = admin("rcft", "migrate-voas", "--rcft", rcft, "--archive", archive, "--now", "2000-01-30T18:00:00", *extra, ok=ok)
    return r.returncode, (json.loads(r.stdout) if r.stdout.strip().startswith("{") else r.stdout + r.stderr)


def version(path):
    return sqlite3.connect(path).execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone()[0]


def digest(path):
    c = sqlite3.connect(path)
    h = hashlib.sha256()
    for (t,) in c.execute("SELECT name FROM sqlite_master WHERE type = 'table' ORDER BY name").fetchall():
        for row in c.execute(f"SELECT * FROM {t} ORDER BY 1, 2"):
            h.update(repr((t, row)).encode())
    return h.hexdigest()


def test_the_migration_refuses_an_undecided_vector_and_a_voa_with_two_vectors(tmp_path):
    rcft, archive = schema7(tmp_path)
    before = digest(rcft)
    code, out = migrate(rcft, archive, ok=(0, 1, 2))  # nothing is recorded about the three rows of w
    assert code != 0 and version(rcft) == "7" and digest(rcft) == before
    c = sqlite3.connect(rcft)
    c.execute("INSERT INTO character_vector (id, label, content_key, space_id, a, status) VALUES (9, 'x', 'key-x', 1, '[9]', 'identified')")
    c.execute("INSERT INTO voa_realization (voa_id, vector_id, row_map) VALUES (6, 9, '[0]')")  # V16.1 on a second vector
    c.commit()
    c.close()
    before = digest(rcft)
    code, out = migrate(rcft, archive, "--decisions", decisions(tmp_path), ok=(0, 1, 2))
    assert code != 0 and version(rcft) == "7" and digest(rcft) == before
    assert "several vectors" in json.dumps(out)


def test_the_migration_keeps_everything_and_says_how(tmp_path):
    rcft, archive = schema7(tmp_path)
    before = str(tmp_path / "rcft-7.db")
    sqlite3.connect(rcft).execute("VACUUM INTO ?", (before,))
    code, rep = migrate(rcft, archive, "--decisions", decisions(tmp_path))
    assert rep["migrated"] is True and rep["problems"] == [] and version(rcft) == "8"
    c = sqlite3.connect(rcft)
    q = lambda sql, *a: c.execute(sql, a).fetchall()
    # 6 rows were 4 VOAs: V1.2 is V1.1 by a proven identity; the three on w are three VOAs
    assert [l for (l,) in q("SELECT label FROM voa ORDER BY id")] == ["V1.1", "V24.1", "V24.2", "V24.3", "V16.1"]
    assert rep["counts"]["voas"] == 5 and rep["counts"]["constructions"] == 8 and rep["counts"]["pending_constructions"] == 1
    how = {k: (h, r) for k, h, r in q("SELECT content_key, how, reason FROM construction")}
    assert how[key_of(A11)] == ("defining", None) and how[key_of(U1_2)] == ("identity", None)
    assert how[key_of(SCE_A11)] == ("construction", None) and how[key_of(E8E8_PRODUCT)] == ("construction", None)   # back from archive.db
    assert q("SELECT identity_id FROM construction_identity") == [("lattice-u1-2-a1",)]
    # every schema-7 row keeps its id; a row that is now a further construction keeps its reference
    assert q("SELECT id, reference FROM construction WHERE content_key = ?", key_of(U1_2)) == [(2, "a reference")]
    # the construction nothing identifies with a stored row is pending on the vector, not a VOA and not dropped
    assert q("SELECT name, vector_id FROM pending_construction") == [("V_D16+", 3)]
    # labels: V1.2 retired by the migration, the older V1.5 re-pointed to the live VOA
    ret = {l: (r, why) for l, r, why in q("SELECT label, replaced_by, reason FROM retired_label")}
    assert ret["V1.2"][0] == "V1.1" and ret["V1.2"][1].startswith("schema 8: one VOA with V1.1") and ret["V1.5"] == ("V1.1", "stored twice: one construction with V1.2")
    # one relation over the three VOAs of w, with evidence and reference, and their V_1
    assert q("SELECT status, evidence_kind, reference FROM vector_relation") == [("different", "v1", "Schellekens' list")]
    assert len(q("SELECT * FROM vector_relation_member")) == 3 and sorted(v for (v,) in q("SELECT value FROM voa_invariant")) == sorted(V1S[:3])
    # a VOA has exactly one vector and every construction realizes it (row maps from the archive, or computed)
    assert q("SELECT COUNT(*) FROM realization") == [(8,)] and q("SELECT row_map FROM realization r JOIN construction c ON c.id = r.construction_id "
                                                                 "WHERE c.content_key = ?", key_of(E8E8_PRODUCT)) == [("[0]",)]
    c.close()
    code, sc = check(rcft)
    assert code == 0 and sc["verdicts"] == {"different": 1, "undecided": 0, "unknown": 0} and sc["pending_constructions"] == 1
    assert json.loads(admin("rcft", "names", "--rcft", rcft).stdout)["ok"]
    # nothing lost: the schema-7 tables rebuilt from the schema-8 file are the schema-7 file's, row by row
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "compare-schema7-8.py"), "--schema7", before, "--schema8", rcft, "--archive", archive],
                       capture_output=True, text=True)
    cmp = json.loads(r.stdout)
    assert r.returncode == 0 and cmp["ok"] and cmp["tables"]["voa"]["rows_schema7"] == 6 and cmp["tables"]["voa"]["equal"]
    assert cmp["beyond_schema7"]["constructions_not_rows_of_schema7"] == 2 and cmp["archive"]["back_as_pending"] == 1
    assert cmp["beyond_schema7"]["labels_retired_by_the_migration"] == ["V1.2"] and cmp["explained"] == {"retired_label": 1, "meta": 2}
    assert "re-pointed" in cmp["tables"]["retired_label"]["explained"][0]["why"]
    # ... and the comparison notices a loss
    damaged = str(tmp_path / "damaged.db")
    sqlite3.connect(rcft).execute("VACUUM INTO ?", (damaged,))
    d = sqlite3.connect(damaged)
    d.execute("UPDATE realization SET row_map = '[1,0]' WHERE construction_id = 1")
    d.commit()
    d.close()
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "compare-schema7-8.py"), "--schema7", before, "--schema8", damaged], capture_output=True, text=True)
    assert r.returncode == 1 and json.loads(r.stdout)["unexplained"] == [{"table": "voa_realization", "n": 1}]
    # a second run writes nothing; the same migration of the same file gives the same content
    d1 = digest(rcft)
    code, again = migrate(rcft, archive, "--decisions", decisions(tmp_path))
    assert again["migrated"] is False and digest(rcft) == d1
    second = str(tmp_path / "second.db")
    sqlite3.connect(before).execute("VACUUM INTO ?", (second,))
    migrate(second, archive, "--decisions", decisions(tmp_path))
    assert digest(second) == d1


def test_the_orchestration_script_rehearses_on_copies(tmp_path):
    rcft, archive = schema7(tmp_path)
    before = digest(rcft)
    script = [sys.executable, str(ROOT / "scripts" / "migrate-schema8.py"), "--rcft", rcft, "--archive", archive, "--decisions", decisions(tmp_path),
              "--now", "2000-01-30T18:00:00"]
    r = subprocess.run(script, capture_output=True, text=True)  # no option: the checks before, nothing written
    assert version(rcft) == "7" and digest(rcft) == before and "checks only" in json.loads(r.stdout)["note"]
    r = subprocess.run(script + ["--rehearse", str(tmp_path / "rehearsal")], capture_output=True, text=True)
    rep = json.loads(r.stdout)
    steps = {s["step"]: s for s in rep["steps"] if "step" in s}
    assert version(rcft) == "7" and digest(rcft) == before  # the originals are only read
    assert version(str(tmp_path / "rehearsal" / "rcft-schema8.db")) == "8"
    assert steps["migrate"]["ok"] and steps["nothing lost"]["ok"] and steps["same-characters"]["ok"] and steps["twice"]["ok"]
    assert steps["migrate again: nothing written"]["ok"] and steps["migrate the schema-7 copy a second time: the same content"]["ok"]
    assert rep["counts"]["voas"] == 5 and rep["counts"]["constructions"] == 8 and rep["counts"]["vectors_with_a_voa"] == 3
    # the made-up names of this database are real ones, so the name check passes; the group check has nothing to fail on
    assert steps["names"]["ok"] and steps["groups"]["ok"] and rep["ok"], [s for s in rep["steps"] if not s.get("ok")]
    # --apply: the file itself, after a local copy of the schema-7 file; a second --apply writes nothing
    r = subprocess.run(script + ["--apply"], capture_output=True, text=True)
    rep = json.loads(r.stdout)
    assert r.returncode == 0 and rep["ok"] and rep["mode"] == "apply" and version(rcft) == "8", [s for s in rep["steps"] if not s.get("ok")]
    copies = list((pathlib.Path(rcft).parent / "backups").glob("rcft-pre-schema8-*.db"))
    assert len(copies) == 1 and version(str(copies[0])) == "7" and digest(str(copies[0])) == before
    assert rep["copies"]["rcft_schema7"] == str(copies[0]) and list((pathlib.Path(rcft).parent / "merge-reports").glob("*-schema8.json"))
    assert {s["step"]: s for s in rep["steps"] if "step" in s}["nothing lost"]["ok"]  # compared with that copy
    after = digest(rcft)
    r = subprocess.run(script + ["--apply"], capture_output=True, text=True)
    rep = json.loads(r.stdout)
    assert r.returncode == 0 and rep["ok"] and "already at schema 8" in rep["note"] and digest(rcft) == after
    assert len(list((pathlib.Path(rcft).parent / "backups").glob("rcft-pre-schema8-*.db"))) == 1  # no second copy


def test_apply_without_a_backup_keeps_no_copy_unless_a_step_fails(tmp_path):
    rcft, archive = schema7(tmp_path)
    before = digest(rcft)
    script = [sys.executable, str(ROOT / "scripts" / "migrate-schema8.py"), "--rcft", rcft, "--archive", archive, "--decisions", decisions(tmp_path),
              "--now", "2000-01-30T18:00:00"]
    # --no-backup: the schema-7 copy that the comparison reads is a temporary file, removed when every step passed
    r = subprocess.run(script + ["--apply", "--no-backup"], capture_output=True, text=True)
    rep = json.loads(r.stdout)
    assert r.returncode == 0 and rep["ok"] and version(rcft) == "8", [s for s in rep["steps"] if not s.get("ok")]
    steps = {s["step"]: s for s in rep["steps"] if "step" in s}
    assert steps["nothing lost"]["ok"] and rep["copies"]["rcft_schema7"] is None and "removed" in rep["copies"]["note"]
    assert not (pathlib.Path(rcft).parent / "backups").exists() and not list(pathlib.Path(rcft).parent.glob(".rcft-pre-schema8-*"))
    # the checks before fail (nothing recorded about the three VOAs of w): nothing is migrated and no copy is made
    rcft2, archive2 = schema7(tmp_path / "undecided")
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "migrate-schema8.py"), "--rcft", rcft2, "--archive", archive2, "--apply", "--no-backup"],
                       capture_output=True, text=True)
    rep = json.loads(r.stdout)
    assert r.returncode == 1 and "nothing is migrated" in rep["note"] and version(rcft2) == "7" and digest(rcft2) == before
    assert not list(pathlib.Path(rcft2).parent.glob(".rcft-pre-schema8-*")) and not (pathlib.Path(rcft2).parent / "backups").exists()
