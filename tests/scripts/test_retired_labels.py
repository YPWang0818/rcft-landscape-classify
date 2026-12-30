"""scripts/update-rcft-db.py: retired labels are never given out again, and a construction of a plan that is a stored
VOA under a retired spec resolves to that VOA (one VOA, one row)."""
import importlib.util
import json
import pathlib
import sqlite3

ROOT = pathlib.Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("update_rcft_db", ROOT / "scripts" / "update-rcft-db.py")
U = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(U)


class NoSets:
    """a candidates.db without any set (the vectors of these tests are rows of rcft.db)"""
    def member_keys(self, space_key, vectors):
        return set()

    def keys(self, space_key):
        return {}


def database():
    c = sqlite3.connect(":memory:")
    c.executescript((ROOT / "schema" / "rcft.sql").read_text())
    c.execute("INSERT INTO modular_data (id, label, content_key, rank, conductor, c_mod8, h, s_hat, dual, n_selfdual, n_pairs) "
              "VALUES (1, '2.4.a', 'md', 2, 4, '1', '[\"0\",\"1/4\"]', '[]', '[0,1]', 1, 0)")
    c.execute("INSERT INTO character_space (id, label, content_key, md_id, c, lambda, chi, a_to_p, principal, completeness, label_high) "
              "VALUES (1, '2.4.a.1', 'sp', 1, '1', '[]', '[]', '[]', '[]', 'bootstrap', 2)")
    for i in (1, 2):
        c.execute("INSERT INTO character_vector (id, label, content_key, space_id, a, status) VALUES (?, ?, ?, 1, ?, 'identified')",
                  (i, f"2.4.a.1.{i}", f"vec{i}", f"[{i}]"))
    for i, key in ((1, "first"), (2, "second")):
        c.execute("INSERT INTO voa (id, label, content_key, name, name_tex, c, family, construction) VALUES (?, ?, ?, 'U1(4)', "
                  "'V_{\\sqrt{4}\\mathbb{Z}}', '1', 'lattice', '{}')", (i, f"V1.{i}", key))
        c.execute("INSERT INTO voa_realization (voa_id, vector_id, row_map) VALUES (?, 1, '[0,1]')", (i,))
    return c


def drop_second(c):
    c.execute("DELETE FROM voa_realization WHERE voa_id = 2")
    c.execute("DELETE FROM voa WHERE id = 2")
    U.retire(c, "voa", "V1.2", "second", "V1.1", "stored twice")


def test_retired_label_table():
    c = database()
    cols = [r[1] for r in c.execute("PRAGMA table_info(retired_label)")]
    assert cols == ["label", "kind", "replaced_by", "content_key", "reason", "retired_at"]


def test_a_retired_label_is_never_given_out_again():
    c = database()
    assert U.next_suffix(c, "voa", "V1.") == 2
    c.execute("DELETE FROM voa_realization WHERE voa_id = 2")
    c.execute("DELETE FROM voa WHERE id = 2")
    assert U.next_suffix(c, "voa", "V1.") == 1  # without the record, V1.2 would be given out again
    U.retire(c, "voa", "V1.2", "second", "V1.1", "stored twice")
    assert U.next_suffix(c, "voa", "V1.") == 2
    # vector labels: numbered after the space's label_high; a retired one is a retired_range row
    c.execute("DELETE FROM character_vector WHERE id = 2")
    U.retire(c, "vector", "2.4.a.1.2", "vec2", None, "deleted")
    assert U.next_suffix(c, "character_vector", "2.4.a.1.") == 2
    assert c.execute("SELECT first, last FROM retired_range").fetchall() == [(2, 2)]
    assert U.next_suffix(c, "voa", "2.4.a.1.") == 0  # kinds do not mix


def test_replaced_by_always_names_a_live_row():
    c = database()
    U.retire(c, "voa", "V1.7", "old", "V1.2", "stored twice")  # V1.2 replaced V1.7 earlier
    drop_second(c)
    assert dict(c.execute("SELECT label, replaced_by FROM retired_label")) == {"V1.7": "V1.1", "V1.2": "V1.1"}


def test_a_retired_spec_resolves_to_its_replacement():
    c = database()
    drop_second(c)
    plan_voas = [{"content_key": "first", "construction": {}}, {"content_key": "second", "construction": {}}]
    r = U.VoaResolver(c, plan_voas)  # every key is stored or retired: no call to voa-admin
    assert r.resolve("first", 1) == (1, "stored")
    assert r.resolve("second", 1) == (1, "retired")
    assert json.loads(json.dumps(r.retired)) == {"second": 1}
    # on the vector the VOA realizes: nothing to write, no problem
    res = {"space": {"content_key": "sp"}, "vectors": [{"verdict": "consistent", "content_key": "vec1", "a": [1], "status": "identified",
           "voa": {"content_key": "second", "name": "U1(4)", "construction": {}, "row_map": [0, 1]}}]}
    assert U.alias_problems(c, res, r) == []
    assert not U.needs_write(c, 1, dict(res, method="seed"), False, r, NoSets())
    # the retired spec on another vector: the stored VOA does not realize it, so the result is blocked
    res["vectors"][0]["content_key"] = "vec2"
    res["vectors"][0]["a"] = [2]
    assert U.alias_problems(c, res, r) == [
        "the construction U1(4) of the vector a = [2] is the VOA V1.1 under another spec (retired), and V1.1 does not realize this vector"]
