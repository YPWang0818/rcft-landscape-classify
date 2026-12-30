"""rcft.db 8: VOAs, their constructions and the relations between the VOAs of a vector (`voa-admin rcft
same-characters | decide | counts | twice`, scripts/update-rcft-db.py).

The rule under test: a character vector does not determine a VOA. A vector carries ANY number of VOAs (1, 3 and 7
here), a VOA has ANY number of constructions (1 and 3 here) and exactly ONE vector, and nothing is decided by the
characters. The vectors are made up (real constructions put on one vector by hand): only the bookkeeping is tested."""
import importlib.util
import json
import sqlite3
import subprocess
import sys
import types

import pytest

from schema8_util import A11, ADMIN, F41, G21, H, ROOT, SCE_A11, U1_2, V1S, add_vector, add_voa, admin, canon, check, database, key_of, relate

pytestmark = pytest.mark.skipif(not ADMIN.exists(), reason="needs build/release/bin/voa-admin")
_spec = importlib.util.spec_from_file_location("update_rcft_db", ROOT / "scripts" / "update-rcft-db.py")
U = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(U)

E8E8 = {"kind": "holomorphic", "c": 16, "V1": "E8,1^2"}
D16P = {"kind": "holomorphic", "c": 16, "V1": "D16,1"}
THREE_CONSTRUCTIONS = [A11, (SCE_A11, "construction", None, []), (U1_2, "identity", None, ["lattice-u1-2-a1"])]


def sizes(tmp_path):
    """vectors with 1, 3 and 7 VOAs; VOAs with 1 and 3 constructions"""
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"one": [("V1.1", THREE_CONSTRUCTIONS, "[0,1]")],
                               "three": [(f"V24.{i + 1}", [H[i]]) for i in range(3)],
                               "seven": [(f"V24.{i + 1}", [H[i]]) for i in range(3, 10)]})
    return path, voa, vec


def connect(path):
    c = sqlite3.connect(path)
    c.execute("PRAGMA foreign_keys = ON")
    return c


def args_for(path, decisions="", accept=False, reason=""):
    return types.SimpleNamespace(rcft=path, decisions=decisions, accept_on_occupied=accept, reason=reason)


def decisions_file(tmp_path, vectors, name="decisions.json"):
    f = tmp_path / name
    f.write_text(json.dumps({"kind": "same-characters", "decided_by": "test", "decided_at": "2000-01-30", "vectors": vectors}))
    return str(f)


def record(vector, groups, relations):
    """a decisions entry: groups = {id: ([specs], v1 or None, same or None)}"""
    voas = []
    for gid, (specs, v1, same) in groups.items():
        g = {"id": gid, "rows": [{"label": gid, "key": key_of(s)} for s in specs]}
        if v1:
            g["v1"] = v1
        if same:
            g["same"] = same
        voas.append(g)
    return {"vector": vector, "vector_key": "key-" + vector, "voas": voas, "relations": relations}


BY_V1 = lambda ids: {"voas": ids, "status": "different", "evidence": {"kind": "v1", "text": "V_1"}, "reference": "Schellekens' list"}


# ---------------------------------------------------------------- the check


def test_vectors_of_one_three_and_seven_voas_and_voas_of_one_and_three_constructions(tmp_path):
    path, voa, vec = sizes(tmp_path)
    code, rep = check(path)
    # nothing is recorded about the three and the seven: undecided, and every pair is listed (3 and 21)
    assert code == 1 and rep["verdicts"] == {"different": 0, "undecided": 2, "unknown": 0} and not rep["problems"]
    by = {v["vector"]: v for v in rep["vectors"]}
    assert set(by) == {"three", "seven"} and by["three"]["n_voas"] == 3 and by["seven"]["n_voas"] == 7
    assert len(by["three"]["undecided_pairs"]) == 3 and len(by["seven"]["undecided_pairs"]) == 21
    # the VOA with three constructions: one defining, one by construction, one by a proven identity with its reference
    (v,) = rep["voas"]
    assert v["voa"] == "V1.1" and v["n_constructions"] == 3
    assert [(c["how"], c.get("identities")) for c in v["constructions"]] == [("defining", None), ("construction", None), ("identity", ["lattice-u1-2-a1"])]
    c = connect(path)
    with c:
        relate(c, vec["three"], [voa[f"V24.{i + 1}"] for i in range(3)], v1={voa[f"V24.{i + 1}"]: V1S[i] for i in range(3)})
        relate(c, vec["seven"], [voa[f"V24.{i + 1}"] for i in range(3, 10)], v1={voa[f"V24.{i + 1}"]: V1S[i] for i in range(3, 10)})
    code, rep = check(path)
    assert code == 0 and rep["ok"] and rep["verdicts"] == {"different": 2, "undecided": 0, "unknown": 0}
    n = rep["counts"]
    # the three counts are three different numbers: 3 vectors, 11 VOAs, 13 constructions
    assert (n["vectors_with_a_voa"], n["voas"], n["constructions"]) == (3, 11, 13)
    assert n["most_voas_on_a_vector"] == 7 and n["most_constructions_of_a_voa"] == 3 and n["vectors_with_several_voas"] == 2
    assert n["voas_with_several_constructions"] == 1 and n["by_how"] == {"construction": 1, "defining": 11, "identity": 1}
    assert json.loads(admin("rcft", "counts", "--rcft", path).stdout)["voas"] == 11
    # --check-characters builds the three constructions of V1.1 and compares them through the row maps
    code, rep = check(path, "--check-characters", "1")
    assert code == 0, rep["problems"]


def test_a_relation_covers_a_set_of_any_size_and_unknown_is_a_status(tmp_path):
    path, voa, vec = sizes(tmp_path)
    seven = [voa[f"V24.{i + 1}"] for i in range(3, 10)]
    c = connect(path)
    with c:
        relate(c, vec["three"], [voa[f"V24.{i + 1}"] for i in range(3)], v1={voa[f"V24.{i + 1}"]: V1S[i] for i in range(3)})
        relate(c, vec["seven"], seven[:6], v1={v: V1S[3 + i] for i, v in enumerate(seven[:6])})  # the seventh is not covered
    code, rep = check(path)
    v = next(v for v in rep["vectors"] if v["vector"] == "seven")
    assert code == 1 and v["verdict"] == "undecided" and len(v["undecided_pairs"]) == 6 and all("V24.10" in p for p in v["undecided_pairs"])
    with c:
        relate(c, vec["seven"], seven, status="unknown")
    code, rep = check(path)
    v = next(v for v in rep["vectors"] if v["vector"] == "seven")
    # `unknown` is a record: the check passes, the vector is listed, the count of VOAs is then an upper bound
    assert code == 0 and v["verdict"] == "unknown" and rep["counts"]["vectors_with_an_unknown_relation"] == 1
    assert rep["verdicts"] == {"different": 1, "undecided": 0, "unknown": 1}


def test_the_rules_the_check_enforces(tmp_path):
    path, voa, vec = sizes(tmp_path)
    c = connect(path)
    problems = lambda: [p["problem"] for p in check(path)[1]["problems"]]
    # how = 'construction' for a construction that is the VOA only through an identity
    with c:
        c.execute("UPDATE construction SET how = 'construction' WHERE content_key = ?", (key_of(U1_2),))
        c.execute("DELETE FROM construction_identity")
    assert any("construction" in p for p in problems())
    # how = 'identity' without the identity it needs
    with c:
        c.execute("UPDATE construction SET how = 'identity' WHERE content_key = ?", (key_of(U1_2),))
    assert any("identit" in p for p in problems())
    with c:
        c.execute("INSERT INTO construction_identity SELECT id, 'lattice-u1-2-a1' FROM construction WHERE content_key = ?", (key_of(U1_2),))
    assert problems() == []
    # two VOAs of one vector that are one VOA by construction: the check says to merge them (never two rows silently)
    with c:
        add_voa(c, vec["one"], "V1.2", [{"kind": "product", "factors": [A11]}], row_map="[0,1]")
    ps = check(path)[1]["problems"]
    assert len(ps) == 1 and "merge" in ps[0]["problem"] and sorted(ps[0]["voas"]) == ["V1.1", "V1.2"]
    twice = json.loads(admin("rcft", "twice", "--rcft", path).stdout)
    assert twice["to_merge"] == 1 and twice["sets"][0]["keep"]["label"] == "V1.1" and twice["sets"][0]["merge"][0]["label"] == "V1.2"
    assert twice["sets"][0]["merge"][0]["how"]["how"] == "construction" and twice["sets"][0]["mergeable"]
    # equal V_1 invariants under a relation `different` by V_1
    with c:
        relate(c, vec["three"], [voa["V24.1"], voa["V24.2"], voa["V24.3"]], v1={voa["V24.1"]: V1S[0], voa["V24.2"]: V1S[0], voa["V24.3"]: V1S[2]})
    assert any("v1" in p.lower() or "V_1" in p for p in problems())


def test_a_voa_has_exactly_one_vector(tmp_path):
    path, voa, vec = sizes(tmp_path)
    c = connect(path)
    # the triggers: a second vector for a VOA is refused, through a realization and through moving a construction
    (cid,) = c.execute("SELECT id FROM construction WHERE content_key = ?", (key_of(SCE_A11),)).fetchone()
    with pytest.raises(sqlite3.IntegrityError, match="exactly one character vector"):
        c.execute("INSERT INTO realization (construction_id, vector_id, row_map) VALUES (?, ?, '[0]')", (cid, vec["three"]))
    with pytest.raises(sqlite3.IntegrityError, match="another character vector"):
        c.execute("UPDATE construction SET voa_id = ?, how = 'decision', reason = 'x' WHERE id = ?", (voa["V24.1"], cid))
    with pytest.raises(sqlite3.IntegrityError, match="delete and insert"):
        c.execute("UPDATE realization SET vector_id = ? WHERE construction_id = ?", (vec["three"], cid))
    c.rollback()
    # the check: a VOA without a vector, and a construction that does not realize the vector of its VOA
    with c:
        c.execute("DELETE FROM realization WHERE construction_id = ?", (cid,))
    code, rep = check(path)
    assert code == 1 and [p["problem"] for p in rep["problems"]] == ["a construction does not realize the one vector of its VOA"]
    with c:
        c.execute("DELETE FROM realization WHERE construction_id IN (SELECT id FROM construction WHERE voa_id = ?)", (voa["V1.1"],))
    code, rep = check(path)
    assert code == 1 and "a VOA must have exactly one character vector" in [p["problem"] for p in rep["problems"]]


# ---------------------------------------------------------------- the schema refuses what the bug stored


def test_the_schema_refuses_the_silent_cases(tmp_path):
    path, voa, vec = sizes(tmp_path)
    c = connect(path)
    bad = lambda sql, *a: pytest.raises(sqlite3.IntegrityError).__enter__() and None
    def refused(sql, args=(), commit=False):
        with pytest.raises(sqlite3.IntegrityError):
            c.execute(sql, args)
            if commit:
                c.commit()
        c.rollback()
    # a construction is stored once, belongs to a VOA, and says how it is that VOA
    refused("INSERT INTO construction (content_key, spec, name, family, voa_id, how) VALUES (?, '{}', 'x', 'affine', ?, 'defining')",
            (key_of(A11), voa["V24.1"]))                                                      # the content key is taken
    refused("INSERT INTO construction (content_key, spec, name, family, voa_id, how) VALUES ('k', '{}', 'x', 'affine', ?, 'defining')",
            (voa["V24.1"],))                                                                  # a second defining construction
    refused("INSERT INTO construction (content_key, spec, name, family, voa_id, how) VALUES ('k', '{}', 'x', 'affine', ?, 'characters')",
            (voa["V24.1"],))                                                                  # equal characters are no reason
    refused("INSERT INTO construction (content_key, spec, name, family, voa_id, how) VALUES ('k', '{}', 'x', 'affine', ?, 'decision')",
            (voa["V24.1"],))                                                                  # a decision without its reason
    refused("INSERT INTO construction (content_key, spec, name, family, voa_id, how, reason) VALUES ('k', '{}', 'x', 'affine', ?, 'construction', 'r')",
            (voa["V24.1"],))                                                                  # a reason where none is wanted
    refused("INSERT INTO construction (content_key, spec, name, family, voa_id, how) VALUES ('k', '{}', 'x', 'affine', 999, 'construction')")
    # the primary construction of a VOA is one of its own
    (other,) = c.execute("SELECT id FROM construction WHERE voa_id = ?", (voa["V24.2"],)).fetchone()
    refused("UPDATE voa SET primary_construction = ? WHERE id = ?", (other, voa["V24.1"]), commit=True)
    # ... and changing it to another of its own is one UPDATE
    (second,) = c.execute("SELECT id FROM construction WHERE content_key = ?", (key_of(U1_2),)).fetchone()
    with c:
        c.execute("UPDATE voa SET primary_construction = ? WHERE id = ?", (second, voa["V1.1"]))
    assert c.execute("SELECT name, n_constructions FROM voa_shown WHERE label = 'V1.1'").fetchone() == ("U1(2)", 3)
    # a relation `different` needs its evidence and reference; its members are VOAs of its vector
    refused("INSERT INTO vector_relation (vector_id, status, decided_by, decided_at) VALUES (?, 'different', 't', 'd')", (vec["three"],))
    refused("INSERT INTO vector_relation (vector_id, status, decided_by, decided_at) VALUES (?, 'same', 't', 'd')", (vec["three"],))
    rid = c.execute("INSERT INTO vector_relation (vector_id, status, decided_by, decided_at) VALUES (?, 'unknown', 't', 'd')", (vec["three"],)).lastrowid
    c.execute("INSERT INTO vector_relation_member VALUES (?, ?)", (rid, voa["V24.1"]))
    with pytest.raises(sqlite3.IntegrityError, match="vector"):
        c.execute("INSERT INTO vector_relation_member VALUES (?, ?)", (rid, voa["V24.4"]))    # a VOA of another vector
    c.rollback()
    # a pending construction is not a stored one, and a stored one is not pending
    pend = "INSERT INTO pending_construction (content_key, vector_id, spec, name, family, row_map, first_seen, source) VALUES (?, ?, '{}', 'x', 'affine', '[0]', 't', 's')"
    with pytest.raises(sqlite3.IntegrityError, match="stored"):
        c.execute(pend, (key_of(A11), vec["three"]))
    c.execute(pend, ("pending-key", vec["three"]))
    with pytest.raises(sqlite3.IntegrityError, match="pending"):
        c.execute("INSERT INTO construction (content_key, spec, name, family, voa_id, how) VALUES ('pending-key', '{}', 'x', 'affine', ?, 'construction')",
                  (voa["V24.1"],))
    c.rollback()
    # retired labels: replaced_by names a live VOA, a live label cannot be retired, a retired label is never a VOA again
    ret = "INSERT INTO retired_label (label, kind, replaced_by, content_key, reason, retired_at) VALUES (?, 'voa', ?, 'k', 'r', 't')"
    refused(ret, ("V9.9", "V9.8"), commit=True)
    with pytest.raises(sqlite3.IntegrityError, match="live"):
        c.execute(ret, ("V24.1", "V24.2"))
    c.execute(ret, ("V9.9", "V24.2"))
    with pytest.raises(sqlite3.IntegrityError, match="retired"):
        c.execute("INSERT INTO voa (label, c, primary_construction) VALUES ('V9.9', '24', 1)")
    c.rollback()


# ---------------------------------------------------------------- decide: what is known about a new construction


def decide(path, tmp_path, vector, new, vectors=None):
    c = connect(path)
    stored = [{"label": l, "key": k, "spec": json.loads(s)} for l, k, s in c.execute(
        "SELECT v.label, c.content_key, c.spec FROM realization r JOIN construction c ON c.id = r.construction_id JOIN voa v ON v.id = c.voa_id "
        "JOIN character_vector cv ON cv.id = r.vector_id WHERE cv.label = ? ORDER BY c.id", (vector,))]
    cmd = ["rcft", "decide", "--rcft", path] + (["--decisions", decisions_file(tmp_path, vectors)] if vectors is not None else [])
    item = {"vector": vector, "vector_key": "key-" + vector, "stored": stored, "new": {"key": key_of(new), "spec": new}}
    return json.loads(admin(*cmd, input=json.dumps({"items": [item]})).stdout)["items"][0]


def test_decide_never_decides_by_characters(tmp_path):
    path = str(tmp_path / "rcft.db")
    database(path, {"w": [("V24.1", [H[0]]), ("V24.2", [H[1]])], "a": [("V1.1", [A11])], "g": [("V14o5.1", [G21])]})
    groups = {f"H{i}": ([H[i]], V1S[i], None) for i in range(3)}
    # nothing recorded: undecided, with what a person needs (V_1 of both sides)
    d = decide(path, tmp_path, "w", H[2], [])
    assert d["verdict"] == "undecided" and d["new"]["v1"] == "C4,10" and [s["v1"] for s in d["stored"]] == ["A1,4^12", "D4,12 A2,6"]
    assert d["not_recorded_against"] == [{"voa": "V24.1", "status": "undecided"}, {"voa": "V24.2", "status": "undecided"}]
    # recorded as different from EVERY VOA of the vector (two here): a new VOA, with the rows to write
    d = decide(path, tmp_path, "w", H[2], [record("w", groups, [BY_V1(["H0", "H1", "H2"])])])
    assert d["verdict"] == "different" and d["different"][0]["reference"]
    (rel,) = d["write"]["relations"]
    assert sorted(rel["members"]) == ["(new)", "V24.1", "V24.2"] and rel["status"] == "different" and rel["reference"] and rel["decided_by"]
    assert sorted((i["voa"], i["value"]) for i in d["write"]["invariants"]) == [("(new)", "C4,10"), ("V24.1", "A1,4^12"), ("V24.2", "D4,12 A2,6")]
    # recorded against one of the two only: undecided
    d = decide(path, tmp_path, "w", H[2], [record("w", groups, [BY_V1(["H0", "H2"])])])
    assert d["verdict"] == "undecided" and d["not_recorded_against"] == [{"voa": "V24.2", "status": "undecided"}]
    # recorded as unknown: not placed either, and the status is passed on
    d = decide(path, tmp_path, "w", H[2], [record("w", groups, [BY_V1(["H0", "H2"]), {"voas": ["H1", "H2"], "status": "unknown"}])])
    assert d["verdict"] == "undecided" and d["not_recorded_against"] == [{"voa": "V24.2", "status": "unknown"}]
    # one VOA with a stored one: by construction, by a proven identity (with its reference), by a recorded theorem
    d = decide(path, tmp_path, "a", SCE_A11, [])
    assert (d["verdict"], d["as"], d["how"]) == ("same", "V1.1", "construction")
    d = decide(path, tmp_path, "a", U1_2, [])
    assert (d["verdict"], d["as"], d["how"], d["identities"]) == ("same", "V1.1", "identity", ["lattice-u1-2-a1"]) and d["identity_references"][0]
    same = {"how": "theorem", "reference": "test: a theorem"}
    d = decide(path, tmp_path, "g", F41, [record("g", {"G": ([G21, F41], None, same)}, [])])
    assert (d["verdict"], d["as"], d["how"]) == ("same", "V14o5.1", "theorem") and "test: a theorem" in d["reason"]


# ---------------------------------------------------------------- the merge: one function places a construction


def plan_voa(spec):
    n = json.loads(admin("charlib", "names", input=json.dumps([{"key": 0, "spec": spec}])).stdout)["names"][0]
    return {"content_key": key_of(spec), "construction": {**spec, "charlib": 1}, "name": n["name"], "name_tex": n["name_tex"], "family": n["family"], "row_map": [0]}


def place(path, c, vector, spec, decisions, report, accept=False):
    vid, vkey = c.execute("SELECT id, content_key FROM character_vector WHERE label = ?", (vector,)).fetchone()
    voa = plan_voa(spec)
    cons = U.Constructions(c, [voa], path)
    occ = U.Occupied(c, args_for(path, decisions, accept, "a person's reason" if accept else ""))
    return U.place(c, cons, occ, vid, vkey, vector, "24", voa, {"host": "test"}, report), occ


def test_the_merge_places_or_pends_and_never_drops(tmp_path):
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"w": [("V24.1", [H[0]]), ("V24.2", [H[1]])], "a": [("V1.1", [A11])]})
    c = connect(path)
    with c:
        relate(c, vec["w"], [voa["V24.1"], voa["V24.2"]], v1={voa["V24.1"]: V1S[0], voa["V24.2"]: V1S[1]})
    none = decisions_file(tmp_path, [], "none.json")
    report = {"added": {}}
    # nothing recorded: a row of pending_construction, once, and no VOA
    with c:
        act, occ = place(path, c, "w", H[2], none, report)
    assert act == "pending" and len(occ.report()["pending"]) == 1
    with c:
        act, _ = place(path, c, "w", H[2], none, report)
    assert act == "pending" and c.execute("SELECT COUNT(*) FROM pending_construction").fetchone()[0] == 1 and report["added"] == {"pending": 1}
    assert c.execute("SELECT COUNT(*) FROM voa").fetchone()[0] == 3
    code, rep = check(path)
    assert code == 0 and rep["pending_constructions"] == 1  # pending is a to-do list, not a failure of the check
    # the record calls it different from both: a new VOA, its relation over the THREE and the invariants; the pending row goes
    groups = {f"H{i}": ([H[i]], V1S[i], None) for i in range(3)}
    rec = decisions_file(tmp_path, [record("w", groups, [BY_V1(["H0", "H1", "H2"])])], "rec.json")
    with c:
        act, _ = place(path, c, "w", H[2], rec, report)
    assert act == "new" and c.execute("SELECT COUNT(*) FROM pending_construction").fetchone()[0] == 0
    assert c.execute("SELECT label FROM voa ORDER BY id DESC LIMIT 1").fetchone()[0] == "V24.3"
    rels = c.execute("SELECT id, status FROM vector_relation WHERE vector_id = ?", (vec["w"],)).fetchall()
    assert len(rels) == 1 and rels[0][1] == "different"  # the relation over two is implied by the one over three: replaced
    assert c.execute("SELECT COUNT(*) FROM vector_relation_member WHERE relation_id = ?", (rels[0][0],)).fetchone()[0] == 3
    assert check(path)[0] == 0
    # one VOA with a stored one: a further construction with how it is known, never a second VOA
    with c:
        act1, _ = place(path, c, "a", SCE_A11, none, report)
        act2, _ = place(path, c, "a", U1_2, none, report)
    assert (act1, act2) == ("attach", "attach")
    assert c.execute("SELECT how FROM construction WHERE voa_id = ? ORDER BY id", (voa["V1.1"],)).fetchall() == [("defining",), ("construction",), ("identity",)]
    assert c.execute("SELECT identity_id FROM construction_identity").fetchall() == [("lattice-u1-2-a1",)]
    code, rep = check(path)
    assert code == 0 and rep["counts"]["voas"] == 4 and rep["counts"]["constructions"] == 6 and rep["counts"]["most_constructions_of_a_voa"] == 3
    # a stored construction again: nothing; on another vector than its VOA's: blocked (a VOA has exactly one vector)
    with c:
        act, _ = place(path, c, "a", U1_2, none, report)
    assert act == "none"
    cons = U.Constructions(c, [plan_voa(U1_2)], path)
    act, why = U.landing(cons, U.Occupied(c, args_for(path, none)), vec["w"], "key-w", "w", plan_voa(U1_2), {})
    assert act == "blocked" and "exactly one character vector" in why
    # --accept-on-occupied: a new VOA on a person's word, no relation: the check then fails on the vector
    with c:
        act, occ = place(path, c, "w", H[3], none, report, accept=True)
    assert act == "new" and occ.report()["accepted"][0]["accepted"] == "a person's reason"
    code, rep = check(path)
    assert code == 1 and rep["verdicts"]["undecided"] == 1


def run_script(*args, ok=(0,)):
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "update-rcft-db.py"), *map(str, args)], capture_output=True, text=True)
    assert r.returncode in ok, r.stderr[-1500:]
    return json.loads(r.stdout) if r.stdout.strip().startswith("{") else r.stdout


def script_args(tmp_path, path):
    mtc = tmp_path / "mtc.json"
    if not mtc.exists():
        mtc.write_text(json.dumps({"meta": {"generated_at": "t", "sha256": "s"}, "records": []}))
    return ["--rcft", path, "--archive", str(tmp_path / "archive.db"), "--candidates", str(tmp_path / "candidates.db"), "--mtc", str(mtc), "--no-backup"]


def test_merging_voas_that_are_one_and_recording_decisions(tmp_path):
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"a": [("V1.1", [A11], "[0,1]"), ("V1.2", [U1_2], "[0,1]"), ("V1.3", [SCE_A11], "[0,1]")],
                               "w": [("V24.1", [H[0]]), ("V24.2", [H[1]])], "h": [("V16.1", [E8E8]), ("V16.2", [D16P])]})
    c = connect(path)
    with c:  # a pending construction on w, and an old label that was replaced by V1.2
        c.execute("INSERT INTO pending_construction (content_key, vector_id, spec, name, name_tex, family, row_map, first_seen, source) "
                  "VALUES (?, ?, ?, 'V(C4,10)', 'x', 'holomorphic', '[0]', 't', 'test')", (key_of(H[2]), vec["w"], canon(H[2])))
        c.execute("INSERT INTO retired_label (label, kind, replaced_by, content_key, reason, retired_at) VALUES ('V1.9', 'voa', 'V1.2', ?, 'stored twice', 't')", (key_of(U1_2),))
    c.close()
    a = script_args(tmp_path, path)
    assert check(path)[0] == 1
    # --merge-stored-twice: the three VOAs on `a` are one VOA (by construction and by an identity): one VOA, three constructions
    dry = run_script(*a, "--merge-stored-twice", "--dry-run")
    assert len(dry["merged"]) == 1 and sorted(m["label"] for m in dry["merged"][0]["merge"]) == ["V1.2", "V1.3"]
    rep = run_script(*a, "--merge-stored-twice")
    assert rep["voas_before"] == 7 and rep["voas_after"] == 5 and rep["integrity_check"] == "ok"
    c = connect(path)
    assert c.execute("SELECT how FROM construction WHERE voa_id = ? ORDER BY id", (voa["V1.1"],)).fetchall() == [("defining",), ("identity",), ("construction",)]
    assert dict(c.execute("SELECT label, replaced_by FROM retired_label")) == {"V1.9": "V1.1", "V1.2": "V1.1", "V1.3": "V1.1"}  # chains re-pointed
    assert c.execute("SELECT COUNT(*) FROM construction").fetchone()[0] == 7  # nothing is lost: every construction is still a row
    assert run_script(*a, "--merge-stored-twice")["merged"] == []
    # a person's decision that two VOAs of a vector are one: --also with its reason, stored with the construction.
    # (V_D16+ = V_E8^2 is FALSE mathematics: it tests the bookkeeping only. Their characters are equal, which is why
    # the characters decide nothing.)
    rep = run_script(*a, "--merge-stored-twice", "--also", "V16.1=V16.2", "--reason", "test: a decision")
    assert [m["how"] for m in rep["merged"][0]["merge"]] == ["decision"] and rep["retired"][0]["replaced_by"] == "V16.1"
    assert c.execute("SELECT how, reason FROM construction WHERE content_key = ?", (key_of(D16P),)).fetchone() == ("decision", "test: a decision")
    # --record-decisions: the record's relation and invariants for w are written, and the pending construction is placed
    groups = {f"H{i}": ([H[i]], V1S[i], None) for i in range(3)}
    rec = decisions_file(tmp_path, [record("w", groups, [BY_V1(["H0", "H1", "H2"])])], "rec.json")
    dry = run_script(*a, "--record-decisions", "--decisions", rec, "--dry-run")
    assert dry["placed"] and c.execute("SELECT COUNT(*) FROM pending_construction").fetchone()[0] == 1  # a dry run writes nothing
    rep = run_script(*a, "--record-decisions", "--decisions", rec)
    assert [p["as"] for p in rep["placed"]] == ["new"] and rep["pending"] == {"before": 1, "after": 0} and rep["same_characters"]["ok"]
    assert c.execute("SELECT COUNT(*) FROM vector_relation_member").fetchone()[0] == 3 and c.execute("SELECT COUNT(*) FROM voa_invariant").fetchone()[0] == 3
    again = run_script(*a, "--record-decisions", "--decisions", rec)
    assert not again["placed"] and again["added"].get("relations", 0) == 0
    # VOAs that a relation calls different are not merged, whatever the reason given (their characters ARE equal)
    bad = run_script(*a, "--merge-stored-twice", "--also", "V24.1=V24.2", "--reason", "test")
    assert bad["merged"] == [] and bad["not_merged"][0]["characters"]["ok"] and "recorded as different" in bad["not_merged"][0]["why"]
    assert c.execute("SELECT COUNT(*) FROM voa WHERE label IN ('V24.1', 'V24.2')").fetchone()[0] == 2
    # the primary construction of a VOA: one option, one UPDATE; the label, the defining construction and every row stay
    rep = run_script(*a, "--primary", f"V1.1={key_of(U1_2)[:16]}")
    assert rep["changed"] == [{"voa": "V1.1", "primary": "U1(2)"}]
    assert c.execute("SELECT name, family, n_constructions FROM voa_shown WHERE label = 'V1.1'").fetchone() == ("U1(2)", "lattice", 3)
    assert c.execute("SELECT content_key FROM construction WHERE voa_id = ? AND how = 'defining'", (voa["V1.1"],)).fetchone()[0] == key_of(A11)
    assert check(path)[0] == 0 and json.loads(admin("rcft", "names", "--rcft", path).stdout)["ok"]


def test_the_recorded_decisions_are_well_formed():
    doc = json.loads((ROOT / "data" / "voa" / "same-characters.json").read_text())
    assert len(doc["vectors"]) >= 17 and doc["decided_by"] and doc["decided_at"]
    for v in doc["vectors"]:
        ids = [g["id"] for g in v["voas"]]
        assert len(ids) == len(set(ids)) >= 2 and v["vector_key"]
        for g in v["voas"]:
            assert g["rows"] and all(r["key"] for r in g["rows"]) and (len(g["rows"]) == 1 or g["same"]["reference"])
        for r in v["relations"]:
            assert r["status"] in ("different", "unknown") and set(r["voas"]) <= set(ids)
            assert r["status"] == "unknown" or (r["reference"] and r["evidence"])
