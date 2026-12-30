"""scripts/update-rcft-db.py on rcft.db 8: labels are append-only. A retired label is never given out again; a merged
VOA's label is retired with replaced_by, which always names a live VOA (a foreign key, chains are re-pointed); and a
construction that was a row of its own before the merge is a construction of that VOA, so it is never stored again.
(Until schema 7 the construction of a retired row lived only in archive.db.)"""
import importlib.util
import sqlite3
import types

import pytest

from schema8_util import A11, ADMIN, ROOT, SCE_A11, U1_2, database, key_of

pytestmark = pytest.mark.skipif(not ADMIN.exists(), reason="needs build/release/bin/voa-admin")
_spec = importlib.util.spec_from_file_location("update_rcft_db", ROOT / "scripts" / "update-rcft-db.py")
U = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(U)


# the link of the two VOAs of setup(): the construction of V1.2 and the one of V1.1 have one construction form
BY_FORM = {"how": "construction", "from": key_of(SCE_A11), "with": key_of(A11)}
link = lambda how, reason: {"how": how, "reason": reason, "from": key_of(SCE_A11), "with": key_of(A11)}


def setup(tmp_path):
    """one vector with A1,1 stored as two VOAs (the state --merge-stored-twice repairs), a second vector with G2,1"""
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"v": [("V1.1", [A11], "[0,1]"), ("V1.2", [SCE_A11], "[0,1]")],
                               "u": [("V14o5.1", [{"kind": "affine", "g": "G2", "k": 1}])]})
    c = sqlite3.connect(path)
    c.execute("PRAGMA foreign_keys = ON")
    return path, c, voa, vec


def test_retired_label_columns_and_schema_version(tmp_path):
    path, c, _, _ = setup(tmp_path)
    assert c.execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone() == ("8",)
    assert [r[1] for r in c.execute("PRAGMA table_info(retired_label)")] == ["label", "kind", "replaced_by", "content_key", "reason", "retired_at"]
    assert [(r[2], r[3], r[4]) for r in c.execute("PRAGMA foreign_key_list(retired_label)")] == [("voa", "replaced_by", "label")]


def test_a_retired_label_is_never_given_out_again(tmp_path):
    path, c, voa, vec = setup(tmp_path)
    assert U.next_suffix(c, "voa", "V1.") == 2
    with c:
        out = U.merge_voas(c, path, voa["V1.1"], voa["V1.2"], BY_FORM, "one construction with V1.1")
    assert out["label"] == "V1.2" and out["replaced_by"] == "V1.1" and out["constructions_moved"] == 1
    assert c.execute("SELECT COUNT(*) FROM voa WHERE label LIKE 'V1.%'").fetchone()[0] == 1
    assert U.next_suffix(c, "voa", "V1.") == 2  # V1.2 is retired: the next VOA at c = 1 is V1.3
    with pytest.raises(sqlite3.IntegrityError, match="retired"):
        c.execute("INSERT INTO voa (label, c, primary_construction) VALUES ('V1.2', '1', 1)")
    c.rollback()
    report = {"added": {}}
    cons = U.Constructions(c, [], path)
    with c:
        vid, _ = U.new_voa(c, "1", {"content_key": "k", "construction": {"x": 1}, "name": "n", "name_tex": None, "family": "affine", "row_map": [0]},
                           c.execute("INSERT INTO character_vector (label, content_key, space_id, a, status) VALUES ('z', 'key-z', 1, '[9]', 'identified')").lastrowid,
                           report, cons)
    assert c.execute("SELECT label FROM voa WHERE id = ?", (vid,)).fetchone()[0] == "V1.3"
    # a vector label: its own kind, kept as a range
    assert U.next_suffix(c, "voa", "1.1.a.24.") == 0  # kinds do not mix


def test_replaced_by_always_names_a_live_voa(tmp_path):
    path, c, voa, vec = setup(tmp_path)
    with c:  # V1.2 replaced V1.7 earlier
        U.retire(c, "voa", "V1.7", key_of(SCE_A11), "V1.2", "stored twice")
        U.merge_voas(c, path, voa["V1.1"], voa["V1.2"], BY_FORM, "one construction with V1.1")
    assert dict(c.execute("SELECT label, replaced_by FROM retired_label")) == {"V1.7": "V1.1", "V1.2": "V1.1"}
    with pytest.raises(sqlite3.IntegrityError):  # the foreign key: no label that is not a live VOA
        with c:
            U.retire(c, "voa", "V1.8", "k", "V1.2", "stored twice")
    with pytest.raises(sqlite3.IntegrityError, match="live"):
        U.retire(c, "voa", "V1.1", "k", "V14o5.1", "wrong: V1.1 is a live VOA")
    c.rollback()


def test_a_merged_voa_is_never_stored_again(tmp_path):
    path, c, voa, vec = setup(tmp_path)
    with c:
        U.merge_voas(c, path, voa["V1.1"], voa["V1.2"], BY_FORM, "one construction with V1.1")
    plan = lambda spec: {"content_key": key_of(spec), "construction": {**spec, "charlib": 1}, "name": "A1,1", "name_tex": "A_{1,1}", "family": "affine", "row_map": [0, 1]}
    args = types.SimpleNamespace(rcft=path, decisions="", accept_on_occupied=False, reason="")
    res = lambda vector, spec: {"method": "seed", "vectors": [{"verdict": "consistent", "content_key": "key-" + vector, "a": [vector],
                                                               "status": "identified", "voa": plan(spec)}]}
    # the spec of the merged row is a construction of V1.1 on its vector: nothing to write, no problem
    cons = U.Constructions(c, [plan(SCE_A11)], path)
    occ = U.Occupied(c, args)
    assert U.landing(cons, occ, vec["v"], "key-v", "v", plan(SCE_A11), {}) == ("none", None)
    assert U.alias_problems(c, res("v", SCE_A11), cons, occ) == []
    # a third spec of the same construction: a further construction of V1.1 (by the identity), not a VOA
    third = plan(U1_2)
    cons = U.Constructions(c, [third], path)
    act, entry = U.landing(cons, occ, vec["v"], "key-v", "v", third, {})
    assert act == "attach" and entry["as"] == "V1.1" and entry["how"] == "identity"
    # ... and on another vector it is blocked: the VOA it is has exactly one vector
    (problem,) = U.alias_problems(c, res("u", U1_2), cons, occ)
    assert "V1.1 under another spec" in problem and "exactly one character vector" in problem
    (problem,) = U.alias_problems(c, res("u", SCE_A11), U.Constructions(c, [plan(SCE_A11)], path), occ)
    assert "is stored as a construction of the VOA V1.1" in problem


def test_merge_voas_refuses_what_is_recorded_as_different(tmp_path):
    from schema8_util import relate
    path, c, voa, vec = setup(tmp_path)
    with c:
        relate(c, vec["v"], [voa["V1.1"], voa["V1.2"]])
    with pytest.raises(RuntimeError, match="recorded as different"):
        U.merge_voas(c, path, voa["V1.1"], voa["V1.2"], link("decision", "a reason"), "x")
    with pytest.raises(RuntimeError, match="one and the same character vector"):
        U.merge_voas(c, path, voa["V1.1"], voa["V14o5.1"], link("decision", "a reason"), "x")
    with c:
        c.execute("DELETE FROM vector_relation_member")
        c.execute("DELETE FROM vector_relation")
    with pytest.raises(RuntimeError, match="needs a reason"):
        U.merge_voas(c, path, voa["V1.1"], voa["V1.2"], link("decision", ""), "x")
    with pytest.raises(RuntimeError, match="not a way of knowing"):
        U.merge_voas(c, path, voa["V1.1"], voa["V1.2"], link("characters", "equal characters"), "x")  # equal characters are no reason
    with pytest.raises(RuntimeError, match="not a way of knowing"):
        U.merge_voas(c, path, voa["V1.1"], voa["V1.2"], link("", None), "x")  # an empty `how` is never turned into a decision
    with pytest.raises(RuntimeError, match="needs no reason"):
        U.merge_voas(c, path, voa["V1.1"], voa["V1.2"], link("construction", "a reason"), "x")
    with pytest.raises(RuntimeError, match="must name a construction of V1.2"):  # the link is between two constructions, one of each VOA
        U.merge_voas(c, path, voa["V1.1"], voa["V1.2"], {"how": "construction", "from": key_of(A11), "with": key_of(A11)}, "x")
