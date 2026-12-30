"""The counts of rcft.db (schema 7 and later): the admissible count of a space (raw, not reduced by Aut) with its depth and
source, the candidate count of a counted space with its state, and scripts/set-space-counts.py."""
import json
import pathlib
import sqlite3
import subprocess
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]


def database():
    c = sqlite3.connect(":memory:")
    c.executescript((ROOT / "schema" / "rcft.sql").read_text())
    c.execute("INSERT INTO modular_data (id, label, content_key, rank, conductor, c_mod8, h, s_hat, dual, n_selfdual, n_pairs) "
              "VALUES (1, '2.4.a', 'md', 2, 4, '1', '[\"0\",\"1/4\"]', '[]', '[0,1]', 1, 0)")
    return c


def space(c, key, completeness, **cols):
    n = c.execute("SELECT COUNT(*) FROM character_space").fetchone()[0]  # a new c per space: (md_id, c) is unique
    names = ["label", "content_key", "md_id", "c", "lambda", "chi", "a_to_p", "principal", "completeness"] + list(cols)
    vals = [key, key, 1, str(17 + n), "[]", "[]", "[]", "[]", completeness] + list(cols.values())
    c.execute(f"INSERT INTO character_space ({', '.join(names)}) VALUES ({', '.join('?' * len(vals))})", vals)


def test_count_columns():
    c = database()
    # the count columns are those of schema 7; the file is at schema 8 (the VOA tables changed, character_space did not)
    assert c.execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone() == ("8",)
    cols = [r[1] for r in c.execute("PRAGMA table_info(character_space)")]
    assert {"candidate_count", "candidate_state", "admissible_count", "admissible_depth", "admissible_source",
            "candidate_source", "viable_count", "label_high"} <= set(cols)


def test_admissible_count_comes_with_depth_and_source():
    c = database()
    space(c, "a", "bootstrap", admissible_count=12, admissible_depth="30", admissible_source="rh-box")
    space(c, "c", "classification")  # c <= 1: not applicable
    for bad in ({"admissible_count": 5}, {"admissible_count": 5, "admissible_depth": "30"},
                {"admissible_count": 5, "admissible_depth": "x", "admissible_source": "rh-box"},
                {"admissible_count": 5, "admissible_depth": "030", "admissible_source": "rh-box"},
                {"admissible_count": 5, "admissible_depth": "30", "admissible_source": "elsewhere"},
                {"admissible_count": -1, "admissible_depth": "30", "admissible_source": "rh-box"}):
        with pytest.raises(sqlite3.IntegrityError):
            space(c, "bad", "bootstrap", **bad)


def test_a_counted_space_has_a_count_or_is_pending():
    c = database()
    space(c, "a", "counted", candidate_count=250000, candidate_state="exact")
    space(c, "b", "counted", candidate_state="pending")
    space(c, "c", "counted", candidate_count=946462, candidate_state="pending")  # the merge's number
    with pytest.raises(sqlite3.IntegrityError):
        space(c, "d", "counted")
    with pytest.raises(sqlite3.IntegrityError):
        space(c, "e", "counted", candidate_count=1, candidate_state="done")


def run_script(tmp_path, c, args, counts=None):
    db = tmp_path / "rcft.db"
    if not db.exists():
        c.commit()
        d = sqlite3.connect(db)
        c.backup(d)
        d.close()
        cand = sqlite3.connect(tmp_path / "candidates.db")  # no candidate set: the vectors are the rows
        cand.executescript((ROOT / "schema" / "candidates.sql").read_text())
        cand.close()
    if counts is not None:
        (tmp_path / "counts.json").write_text(json.dumps(counts))
        args = args + ["--counts", str(tmp_path / "counts.json")]
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "set-space-counts.py"), "--rcft", str(db)] + args,
                       capture_output=True, text=True)
    return r.returncode, json.loads(r.stdout), sqlite3.connect(db)


def test_set_space_counts_writes_refuses_and_checks(tmp_path):
    c = database()
    space(c, "a", "bootstrap")
    space(c, "b", "counted", candidate_count=946462, candidate_state="pending")
    c.execute("INSERT INTO character_vector (label, content_key, space_id, a, status, orbit_size) "
              "VALUES ('a.1', 'v1', 1, '[1]', 'identified', 3)")
    adm = {"admissible_count": 10, "admissible_depth": "30", "admissible_source": "rh-box"}
    rc, rep, db = run_script(tmp_path, c, ["--dry-run"], {"spaces": [{"space_key": "a", **adm}]})
    assert rc == 0 and rep["written"] is False and db.execute("SELECT admissible_count FROM character_space WHERE label = 'a'").fetchone() == (None,)
    entries = [{"space_key": "a", **adm}, {"space_key": "b", "candidate_count": 250000, "candidate_state": "exact"}]
    rc, rep, db = run_script(tmp_path, c, [], {"spaces": entries})
    assert rc == 0 and rep["written"] and rep["set"] == {"admissible": 1, "candidate": 1}
    assert db.execute("SELECT candidate_count, candidate_state FROM character_space WHERE label = 'b'").fetchone() == (250000, "exact")
    rc, rep, db = run_script(tmp_path, c, [], {"spaces": entries})  # again: nothing changes
    assert rc == 0 and rep["unchanged"] == 2
    rc, rep, db = run_script(tmp_path, c, [], {"spaces": [{"space_key": "a", **adm, "admissible_count": 11}]})
    assert rc == 1 and rep["refused"] and rep["written"] is False  # a stored count is not silently changed
    rc, rep, db = run_script(tmp_path, c, [], {"spaces": [{"space_key": "zz", **adm}]})
    assert rc == 1 and rep["missing"] == ["zz"]
    rc, rep, db = run_script(tmp_path, c, ["--check", "--max-c", "100"])
    assert rc == 0 and rep["spaces"] == 2 and rep["over_admissible"] == [] and rep["pending"] == []
    db.execute("UPDATE character_space SET admissible_count = 2 WHERE label = 'a'")
    db.commit()
    rc, rep, db = run_script(tmp_path, c, ["--check", "--max-c", "100"])
    assert rc == 1 and rep["over_admissible"] == [{"space": "a", "vectors": 3, "admissible": 2}]
