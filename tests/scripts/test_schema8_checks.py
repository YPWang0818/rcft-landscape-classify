"""The rules of schema 8 that are easy to get wrong, one group of tests per rule (f1 to f9). The comments "guards
against" name the failure a test is there to catch.

The rule behind all of them: a character vector carries any number of VOAs, a VOA has any number of constructions,
and what a construction says about how it is known to be its VOA (`how`, `same_as`, `reason`, the identities) is a
statement about THAT construction and the construction it names (the chain of the VOA, `voa-admin rcft chain`).

  1  --merge-stored-twice: no decision that nobody made; the reason of --also for its pair only
  2  the migration: a decision is stored where it was made; the check refuses a statement that is false for its pair
  3  identities that are redundant (two proofs, a triangle); a refused merge writes nothing to archive.db / candidates.db
  4  --record-decisions looks at every vector
  5  nothing is deleted or overwritten without a record
  6  several results of one space; the report of the other groups of an identification
  7  the whole current group against the name; "not decided" is not "no group"
  8  the triggers on UPDATE and REPLACE; a migrated file has the schema of a fresh one
  9  the smaller points: a trial identity table, a retired label whose construction is pending, a VOA without a vector,
     --primary takes a key
"""
import copy
import json
import pathlib
import sqlite3
import subprocess
import sys

import pytest

import test_migrate_schema8 as M
import test_same_characters as T
from schema8_util import A11, ADMIN, F41, G21, H, ROOT, SCE_A11, U1_2, V1S, add_voa, admin, canon, check, database, key_of, relate

pytestmark = pytest.mark.skipif(not ADMIN.exists(), reason="needs build/release/bin/voa-admin")
U = T.U
E8E8, D16P = T.E8E8, T.D16P
PROD = lambda spec: {"kind": "product", "factors": [spec]}  # the same construction again (one construction form)
ID = "lattice-u1-2-a1"  # U1(2) = A1,1


def rows(path, where="1"):
    """(VOA, name, how, the name of the construction it is linked to, reason, identities) of every construction"""
    c = sqlite3.connect(path)
    out = c.execute("SELECT v.label, c.name, c.how, (SELECT p.name FROM construction p WHERE p.id = c.same_as), c.reason, "
                    "(SELECT group_concat(identity_id) FROM (SELECT identity_id FROM construction_identity i WHERE i.construction_id = c.id "
                    f"ORDER BY identity_id)) FROM construction c JOIN voa v ON v.id = c.voa_id WHERE {where} ORDER BY c.id").fetchall()
    c.close()
    return out


def says(path, spec):
    """(how, the key of the construction it names, reason, [identities]) of one construction"""
    c = sqlite3.connect(path)
    how, same_as, reason, cid = c.execute("SELECT c.how, (SELECT p.content_key FROM construction p WHERE p.id = c.same_as), c.reason, c.id "
                                          "FROM construction c WHERE c.content_key = ?", (key_of(spec),)).fetchone()
    ids = sorted(i for (i,) in c.execute("SELECT identity_id FROM construction_identity WHERE construction_id = ?", (cid,)))
    c.close()
    return how, same_as, reason, ids


def problems(path):
    return [p["problem"] for p in check(path)[1]["problems"]]


def chain(path, constructions, links=(), root=None):
    """`voa-admin rcft chain` for one VOA: constructions [(id, spec)], links [(spec a, spec b, how, reason)]"""
    doc = {"voas": [{"voa": "V", "root": key_of(root or constructions[0][1]),
                     "constructions": [{"id": i, "key": key_of(s), "spec": s} for i, s in constructions],
                     "links": [{"a": key_of(a), "b": key_of(b), "how": h, "reason": r} for a, b, h, r in links]}]}
    return json.loads(admin("rcft", "chain", "--rcft", path, input=json.dumps(doc)).stdout)["voas"][0]


# ================================================================ the chain itself (voa-admin rcft chain)

def test_the_chain_of_voas_with_one_three_and_seven_constructions(tmp_path):
    path = str(tmp_path / "rcft.db")
    database(path, {"a": [("V1.1", [A11], "[0,1]")]})
    # one construction: nothing to say
    one = chain(path, [(1, A11)])
    assert one["statements"] == [] and one["unreached"] == [] and one["links_not_used"] == []
    # three: by construction and by an identity, each linked to the construction that says so
    three = {s["key"]: s for s in chain(path, [(1, A11), (2, SCE_A11), (3, U1_2)])["statements"]}
    assert (three[key_of(SCE_A11)]["how"], three[key_of(SCE_A11)]["same_as"]) == ("construction", key_of(A11))
    assert (three[key_of(U1_2)]["how"], three[key_of(U1_2)]["same_as"], three[key_of(U1_2)]["identities"]) == ("identity", key_of(A11), [ID])
    # seven: the strongest links are used (a minimum spanning tree grown from the defining construction); a recorded
    # decision keeps its own text on a construction it is about; a recorded link that the tree does not need is returned
    seven = [(1, A11), (2, SCE_A11), (3, U1_2), (4, PROD(A11)), (5, PROD(U1_2)), (6, G21), (7, F41)]
    links = [(G21, U1_2, "decision", "d1: G2,1 is U1(2)'s VOA (test)"), (F41, G21, "decision", "d2: F4,1 is G2,1's VOA (test)"),
             (F41, A11, "theorem", "t3: F4,1 is A1,1's VOA (test)"), (SCE_A11, U1_2, "decision", "d4: not needed (test)")]
    out = chain(path, seven, links)
    st = {s["key"]: s for s in out["statements"]}
    assert out["unreached"] == [] and len(st) == 6 and key_of(A11) not in st
    assert st[key_of(PROD(A11))]["how"] == "construction" and st[key_of(SCE_A11)]["how"] == "construction"
    assert (st[key_of(PROD(U1_2))]["how"], st[key_of(PROD(U1_2))]["same_as"]) == ("construction", key_of(U1_2))  # U1(2) again: by construction with U1(2), not by the identity with A1,1
    assert (st[key_of(U1_2)]["how"], st[key_of(U1_2)]["identities"]) == ("identity", [ID])
    assert (st[key_of(G21)]["how"], st[key_of(G21)]["same_as"], st[key_of(G21)]["reason"]) == ("decision", key_of(U1_2), links[0][3])
    # F4,1 has a theorem (with A1,1) and a decision (with G2,1): the theorem is the stronger statement
    assert (st[key_of(F41)]["how"], st[key_of(F41)]["same_as"], st[key_of(F41)]["reason"]) == ("theorem", key_of(A11), links[2][3])
    assert sorted(l["reason"] for l in out["links_not_used"]) == [links[1][3], links[3][3]]  # in full, with their text
    # every statement leads to the defining construction
    for k in st:
        seen = set()
        while k != key_of(A11):
            assert k not in seen
            seen.add(k)
            k = st[k]["same_as"]
    # the same question gives the same answer (the order of the input does not matter)
    again = chain(path, list(reversed(seven)), list(reversed(links)), root=A11)
    assert {s["key"]: s for s in again["statements"]} == st
    # a construction that nothing links is said, never attached by a guess
    lone = chain(path, [(1, A11), (2, G21), (3, SCE_A11)])
    assert lone["unreached"] == [key_of(G21)] and [s["key"] for s in lone["statements"]] == [key_of(SCE_A11)]
    # another root: the links are the same, the directions follow the root
    rooted = {s["key"]: s for s in chain(path, [(1, A11), (2, SCE_A11), (3, U1_2)], root=U1_2)["statements"]}
    assert key_of(U1_2) not in rooted and rooted[key_of(A11)]["how"] == "identity" and rooted[key_of(A11)]["same_as"] == key_of(U1_2)


# ================================================================ f1

def stored_twice(tmp_path):
    """V1.1 = [A1,1]; V1.2 = [U1(2) (defining), A1,1 as an extension (by a decision about THAT pair)]; the identity
    U1(2) = A1,1 is not in this database. V16.1, V16.2: two holomorphic VOAs with equal characters."""
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"p": [("V1.1", [A11], "[0,1]"),
                                     ("V1.2", [U1_2, (SCE_A11, "decision", "a person: U1(2)'s VOA has this construction (test)", [])], "[0,1]")],
                               "h": [("V16.1", [E8E8]), ("V16.2", [D16P])]})
    c = sqlite3.connect(path)
    c.execute("DELETE FROM identity_side WHERE identity_id = ?", (ID,))
    c.execute("DELETE FROM identity WHERE id = ?", (ID,))
    c.commit()
    c.close()
    return path, voa, vec


def test_f1_the_merge_links_the_constructions_that_are_linked_and_invents_no_decision(tmp_path):
    path, voa, vec = stored_twice(tmp_path)
    a = T.script_args(tmp_path, path)
    plan = json.loads(admin("rcft", "twice", "--rcft", path).stdout)
    (st,) = [s for s in plan["sets"] if s["keep"]["label"] == "V1.1"]
    # the link is between the construction of V1.2 that IS A1,1 by construction and the construction of V1.1; the
    # defining constructions (U1(2) and A1,1) are not linked by anything here
    assert st["mergeable"] and st["merge"][0]["how"] == {"how": "construction", "from": key_of(SCE_A11), "from_name": "A1,1",
                                                          "with": key_of(A11), "with_name": "A1,1"}
    rep = T.run_script(*a, "--merge-stored-twice")  # (guards against: RuntimeError "how = 'decision' needs a reason")
    assert [m["label"] for m in rep["merged"][0]["merge"]] == ["V1.2"] and rep["same_characters"]["n_problems"] == 0
    # what each construction says is true for it: the extension is A1,1 by construction; U1(2) is its VOA by the decision
    # that was made about U1(2) and the extension, with that text
    assert says(path, SCE_A11) == ("construction", key_of(A11), None, [])
    assert says(path, U1_2) == ("decision", key_of(SCE_A11), "a person: U1(2)'s VOA has this construction (test)", [])
    assert says(path, A11) == ("defining", None, None, [])
    c = sqlite3.connect(path)
    assert c.execute("SELECT COUNT(*) FROM construction WHERE how = 'decision'").fetchone()[0] == 1  # the one that was there
    assert c.execute("SELECT replaced_by FROM retired_label WHERE label = 'V1.2'").fetchone() == ("V1.1",)


def test_f1_the_reason_of_also_is_used_for_its_pair_only(tmp_path):
    path, voa, vec = stored_twice(tmp_path)
    a = T.script_args(tmp_path, path)
    reason = "ONLY ABOUT V16: a person says the two rows are one VOA (test; false mathematics)"
    rep = T.run_script(*a, "--merge-stored-twice", "--also", "V16.1=V16.2", "--reason", reason)
    by = {m["keep"]: m for m in rep["merged"]}
    assert by["V16.1"]["by_decision"] == reason and "by_decision" not in by["V1.1"]
    assert says(path, D16P) == ("decision", key_of(E8E8), reason, [])
    # no construction of the other vector got that reason (guards against: it was stored for U1(2))
    assert [r for r in rows(path, "v.label = 'V1.1'") if r[4] and "V16" in r[4]] == []
    assert says(path, U1_2)[2] == "a person: U1(2)'s VOA has this construction (test)"
    c = sqlite3.connect(path)
    assert "ONLY ABOUT V16" in c.execute("SELECT reason FROM retired_label WHERE label = 'V16.2'").fetchone()[0]
    assert "V16" not in c.execute("SELECT reason FROM retired_label WHERE label = 'V1.2'").fetchone()[0]
    assert check(path)[0] == 0


def test_f1_a_pair_that_nothing_links_is_not_merged_and_an_empty_how_is_no_decision(tmp_path):
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"h": [("V16.1", [E8E8]), ("V16.2", [D16P])]})
    a = T.script_args(tmp_path, path)
    before = M.digest(path)
    rep = T.run_script(*a, "--merge-stored-twice")  # equal characters, nothing recorded: nothing to merge
    assert rep["merged"] == [] and M.digest(path) == before
    c = T.connect(path)
    for how in ("", None, "characters"):
        with pytest.raises(RuntimeError, match="not a way of knowing"):
            U.merge_voas(c, path, voa["V16.1"], voa["V16.2"], {"how": how, "from": key_of(D16P), "with": key_of(E8E8)}, "x")
    with pytest.raises(RuntimeError, match="nothing links"):  # a claim that the naming code does not confirm
        U.merge_voas(c, path, voa["V16.1"], voa["V16.2"], {"how": "construction", "from": key_of(D16P), "with": key_of(E8E8)}, "x")
    c.rollback()
    assert M.digest(path) == before


def test_f1_three_and_seven_voas_of_one_vector_merge_each_by_its_own_link(tmp_path):
    path = str(tmp_path / "rcft.db")
    # seven VOAs on one vector that are ONE VOA: three by construction, one by the identity, and a VOA of three
    # constructions whose defining one is linked to nothing outside it; three VOAs on another vector, one of them alone
    seven = [("V1.1", [A11], "[0,1]"), ("V1.2", [SCE_A11], "[0,1]"), ("V1.3", [U1_2], "[0,1]"), ("V1.4", [PROD(A11)], "[0,1]"),
             ("V1.5", [PROD(SCE_A11)], "[0,1]"), ("V1.6", [PROD(U1_2)], "[0,1]"),
             ("V1.7", [G21, (PROD(PROD(A11)), "decision", "a person: G2,1's VOA has this construction (test)", []),
                       (PROD(G21), "construction", None, [])], "[0,1]")]
    voa, vec = database(path, {"s": seven, "t": [("V2.1", [F41], "[0,1]"), ("V2.2", [PROD(F41)], "[0,1]"), ("V2.3", [G21 | {"k": 2}], "[0,1]")]})
    a = T.script_args(tmp_path, path)
    rep = T.run_script(*a, "--merge-stored-twice")
    assert rep["voas_before"] == 10 and rep["voas_after"] == 3 and rep["same_characters"]["n_problems"] == 0
    got = {r[1] + "|" + str(i): r for i, r in enumerate(rows(path, "v.label = 'V1.1'"))}
    assert len(got) == 9 and sum(r[2] == "defining" for r in got.values()) == 1
    assert says(path, U1_2) == ("identity", key_of(A11), None, [ID])
    assert says(path, PROD(U1_2)) == ("construction", key_of(U1_2), None, [])  # U1(2) twice: one construction, not the identity again
    assert says(path, PROD(PROD(A11)))[0] == "construction"
    # the decision that was made inside V1.7 is still stored once, with its text, on a construction it is about
    assert says(path, G21) == ("decision", key_of(PROD(PROD(A11))), "a person: G2,1's VOA has this construction (test)", [])
    assert says(path, PROD(G21)) == ("construction", key_of(G21), None, [])
    c = sqlite3.connect(path)
    assert dict(c.execute("SELECT label, replaced_by FROM retired_label")) == {**{f"V1.{i}": "V1.1" for i in range(2, 8)}, "V2.2": "V2.1"}
    assert c.execute("SELECT COUNT(*) FROM voa").fetchone()[0] == 3 and c.execute("SELECT COUNT(*) FROM construction").fetchone()[0] == 12


# ================================================================ f2

def test_f2_the_migration_stores_a_decision_where_it_was_made(tmp_path, monkeypatch):
    # vector a: G2,1 (first row), A1,1, U1(2). A person recorded "G2,1 = A1,1" (false mathematics: the bookkeeping only);
    # U1(2) is A1,1 by the identity. Guards against: both A1,1 and U1(2) stored "by identity" with G2,1, and the
    # decision stored nowhere.
    monkeypatch.setattr(M, "ROWS", {"a": [("V1.1", G21, "[0,1]"), ("V1.2", A11, "[0,1]"), ("V1.3", U1_2, "[0,1]")]})
    rcft, archive = M.schema7(tmp_path)
    for f, t in ((rcft, "retired_label"), (archive, "provenance")):
        c = sqlite3.connect(f)
        c.execute(f"DELETE FROM {t}")
        c.commit()
        c.close()
    text = "REVIEW-TEST: a person says G2,1 = A1,1 here"
    dec = T.decisions_file(tmp_path, [{"vector": "a", "vector_key": "key-a", "relations": [], "voas": [
        {"id": "X", "rows": [{"label": "V1.1", "key": key_of(G21)}, {"label": "V1.2", "key": key_of(A11)}], "same": {"how": "decision", "reference": text}}]}])
    code, rep = M.migrate(rcft, archive, "--decisions", dec)
    assert rep["migrated"] and rep["constructions_by_how"] == {"defining": 1, "decision": 1, "identity": 1}
    assert says(rcft, G21) == ("defining", None, None, [])
    how, same_as, reason, ids = says(rcft, A11)
    assert (how, same_as, ids) == ("decision", key_of(G21), []) and text in reason
    assert says(rcft, U1_2) == ("identity", key_of(A11), None, [ID])  # with A1,1: the identity says nothing about G2,1
    c = sqlite3.connect(rcft)
    retired = dict(c.execute("SELECT label, reason FROM retired_label"))
    assert text in retired["V1.2"] and "with its construction A1,1" in retired["V1.3"] and ID in retired["V1.3"]
    assert check(rcft, "--decisions", dec)[0] == 0
    by = {m["label"]: m for m in rep["rows_now_further_constructions"]}
    assert by["V1.2"]["how"] == "decision" and by["V1.3"]["how"] == "identity" and by["V1.3"]["same_as"] == "A1,1"


def test_f2_the_check_refuses_a_statement_that_is_false_for_its_pair(tmp_path):
    d = lambda name: str(tmp_path / name)
    # the state of f2: A1,1 "by the identity U1(2) = A1,1" with G2,1
    database(d("a.db"), {"a": [("V1.1", [G21, (A11, "identity", None, [ID])], "[0,1]")]})
    assert any("do not have one canonical form" in p for p in problems(d("a.db")))
    # how = 'construction' for two constructions with different forms
    database(d("b.db"), {"a": [("V1.1", [A11, (U1_2, "construction", None, [])], "[0,1]")]})
    assert any("do not have one form by construction" in p for p in problems(d("b.db")))
    # an identity that says nothing about the pair
    database(d("c.db"), {"a": [("V1.1", [A11, (U1_2, "identity", None, ["lattice-d16-plus"])], "[0,1]")]})
    assert any("do not suffice" in p for p in problems(d("c.db")))
    # the right statement on the wrong pair: U1(2) "by the identity" with G2,1, which is the VOA only by a decision
    cons = [G21, (A11, "decision", "a person (test)", []), (U1_2, "identity", None, [ID], 0)]
    database(d("d.db"), {"a": [("V1.1", cons, "[0,1]")]})
    assert any("do not have one canonical form" in p for p in problems(d("d.db")))
    cons[2] = (U1_2, "identity", None, [ID], 1)  # ... and with A1,1, which it is about: right
    database(d("e.db"), {"a": [("V1.1", cons, "[0,1]")]})
    assert check(d("e.db"))[0] == 0
    # a decision where the naming code itself links the two: weaker than what is known
    database(d("f.db"), {"a": [("V1.1", [A11, (U1_2, "decision", "a person (test)", [])], "[0,1]")]})
    assert any("weaker statement than what is known" in p for p in problems(d("f.db")))
    # ... also when the two are not neighbours in the chain: A1,1 -(decision)- G2,1 -(decision)- A1,1 as an extension
    database(d("g.db"), {"a": [("V1.1", [A11, (G21, "decision", "x (test)", []), (SCE_A11, "decision", "y (test)", [], 1)], "[0,1]")]})
    assert any("weaker statement than what is known" in p for p in problems(d("g.db")))
    # the statements must lead to the defining construction: two that name each other do not (the schema lets a row
    # name any construction of its VOA; the check follows the chain)
    database(d("h.db"), {"a": [("V1.1", [A11, (SCE_A11, "construction", None, []), (PROD(A11), "construction", None, [], 1)], "[0,1]")]})
    c = sqlite3.connect(d("h.db"))
    ids = dict(c.execute("SELECT name || how || id, id FROM construction"))
    two, three = sorted(i for i in ids.values())[1:]
    c.execute("UPDATE construction SET same_as = ? WHERE id = ?", (three, two))
    c.commit()
    c.close()
    assert any("does not end at the defining construction" in p for p in problems(d("h.db")))


# ================================================================ f3

def second_proof(tmp_path, path):
    """a second identity with the sides of lattice-u1-2-a1, recorded in the database"""
    table = json.loads((ROOT / "data" / "voa" / "identities.json").read_text())
    dup = copy.deepcopy(next(e for e in table["identities"] if e["id"] == ID))
    dup["id"], dup["reference"] = "second-proof-u1-2-a1", "another theorem for the same identity (test)"
    table["identities"].append(dup)
    f = tmp_path / "ids.json"
    f.write_text(json.dumps(table))
    admin("rcft", "identities", "--rcft", path, "--record", str(f))
    return str(f)


def test_f3_two_identities_that_each_suffice(tmp_path):
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"a": [("V1.1", [A11], "[0,1]")], "b": [("V2.1", [F41], "[0,1]")]})
    second_proof(tmp_path, path)
    out = T.decide(path, tmp_path, "a", U1_2)
    # (guards against: identities = ["lattice-u1-2-a1+second-proof-u1-2-a1"], which is no row of `identity`)
    assert (out["verdict"], out["as"], out["with"], out["how"], out["identities"]) == ("same", "V1.1", key_of(A11), "identity", [ID])
    c = T.connect(path)
    report = {"added": {}}
    with c:
        act, _ = T.place(path, c, "a", U1_2, "", report)  # (guards against: FOREIGN KEY constraint failed)
    assert act == "attach" and says(path, U1_2) == ("identity", key_of(A11), None, [ID])
    assert check(path)[0] == 0
    # a row that lists the other proof, or both, is as true: the check accepts any sufficient set that is listed
    for ids in (["second-proof-u1-2-a1"], [ID, "second-proof-u1-2-a1"]):
        with c:
            c.execute("DELETE FROM construction_identity")
            c.executemany("INSERT INTO construction_identity (construction_id, identity_id) SELECT id, ? FROM construction WHERE how = 'identity'", [(i,) for i in ids])
        assert check(path)[0] == 0, ids
    with c:  # ... and none is not
        c.execute("DELETE FROM construction_identity")
    assert any("do not suffice" in p for p in problems(path))


def seed_plan(tmp_path, name, space, vectors, completeness="partial", c="8"):
    """a plan as `voa-admin rcft seed` writes it, by hand: [(a, [specs])] -> the file. (The test databases hold one
    datum with a space at c = 24; a plan's space is another space of that datum, at another c.)"""
    res = {"mergeable": True, "blocked": [], "method": "seed", "result_id": 1, "atlas_id": "T-1", "c": c, "md_key": "md",
           "algo_version": "test", "params_hash": "", "completeness": completeness,
           "space": {"content_key": space, "lambda": [], "chi": [], "resonant": [], "a_to_p": [], "principal": []},
           "vectors": [{"verdict": "consistent", "content_key": U.vector_key(space, a), "a": a, "status": "identified", "orbit_size": 1,
                        "voas": [dict(T.plan_voa(s), row_map=[0, 1]) for s in specs]} for a, specs in vectors]}
    f = tmp_path / name
    f.write_text(json.dumps({"code_version": "test", "results": [res], "skipped": []}))
    return str(f)


def state(tmp_path):
    """what a merge can have written outside rcft.db: the rows of archive.db and the candidate sets"""
    out = {}
    for f in ("archive.db", "candidates.db"):
        c = sqlite3.connect(str(tmp_path / f))
        for (t,) in c.execute("SELECT name FROM sqlite_master WHERE type = 'table' AND name NOT LIKE 'sqlite_%' ORDER BY name").fetchall():
            out[f"{f}:{t}"] = c.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0]
        c.close()
    return out


def run_main(monkeypatch, *argv):
    """the merge itself (scripts/update-rcft-db.py main), in this process"""
    monkeypatch.setattr(sys, "argv", ["update-rcft-db.py", *map(str, argv)])
    return U.main()


def test_f3_a_merge_that_rcft_db_refuses_writes_nothing_to_archive_db_and_candidates_db(tmp_path, monkeypatch, capsys):
    path = str(tmp_path / "rcft.db")
    database(path, {"a": [("V1.1", [A11], "[0,1]")]})
    a = T.script_args(tmp_path, path)
    plan = seed_plan(tmp_path, "plan.json", "space-f3", [([1], [G21]), ([2], [F41])])
    assert run_main(monkeypatch, *a, "--seed-plan", plan, "--dry-run") == 0  # makes archive.db and candidates.db
    before, digest = state(tmp_path), M.digest(path)
    # the write of rcft.db fails at its last step (here: the name pass). Guards against: a failure of a rule of rcft.db,
    # such as the foreign key of f3, coming AFTER archive.db and candidates.db were written
    real = U.apply_names

    def fails(rc, rcft_path):
        raise RuntimeError("a rule of rcft.db refuses the merge (test)")

    monkeypatch.setattr(U, "apply_names", fails)
    with pytest.raises(RuntimeError, match="refuses the merge"):
        run_main(monkeypatch, *a, "--seed-plan", plan)
    assert state(tmp_path) == before and M.digest(path) == digest  # nothing anywhere
    # the same merge without the failure writes all three
    monkeypatch.setattr(U, "apply_names", real)
    assert run_main(monkeypatch, *a, "--seed-plan", plan) == 0
    capsys.readouterr()
    after = state(tmp_path)
    assert after["candidates.db:cand_set"] > before["candidates.db:cand_set"] and after["archive.db:merge_log"] == before["archive.db:merge_log"] + 1
    c = sqlite3.connect(path)
    assert c.execute("SELECT COUNT(*) FROM voa").fetchone()[0] == 3
    assert c.execute("SELECT candidate_count FROM character_space WHERE content_key = 'space-f3'").fetchone()[0] == 2  # read back from candidates.db
    assert check(path)[0] == 0


# ================================================================ f4

def test_f4_record_decisions_looks_at_every_vector(tmp_path):
    path = str(tmp_path / "rcft.db")
    # a: two VOAs that are one by the identity; b: K = [F4,1], M = [G2,1 (defining), F4,1 as a product (by a decision)];
    # s: three VOAs, two of them one by construction. The record has an entry for none of them.
    voa, vec = database(path, {"a": [("V1.1", [A11], "[0,1]"), ("V1.2", [U1_2], "[0,1]")],
                               "b": [("V2.1", [F41], "[0,1]"), ("V2.2", [G21, (PROD(F41), "decision", "a person: G2,1's VOA has this construction (test)", [])], "[0,1]")],
                               "s": [("V24.1", [H[0]]), ("V24.2", [H[1]]), ("V24.3", [PROD(H[0])])]})
    a = T.script_args(tmp_path, path)
    empty = T.decisions_file(tmp_path, [], "empty.json")
    plan = json.loads(admin("rcft", "decide", "--rcft", path, "--record", empty, ok=(0, 1)).stdout)
    assert plan["vectors_looked_at"] == 3 and sorted(m["merge"] for e in plan["vectors"] for m in e["merge"]) == ["V1.2", "V2.2", "V24.3"]
    rep = T.run_script(*a, "--record-decisions", "--decisions", empty)
    # (guards against: merged = [], and same-characters failed with "merge them")
    assert sorted(m["label"] for m in rep["merged"]) == ["V1.2", "V2.2", "V24.3"]
    assert says(path, U1_2) == ("identity", key_of(A11), None, [ID])
    # V2.2 joins V2.1 through ITS construction that is F4,1 (never "the first construction of each")
    assert says(path, PROD(F41)) == ("construction", key_of(F41), None, [])
    assert says(path, G21) == ("decision", key_of(PROD(F41)), "a person: G2,1's VOA has this construction (test)", [])
    assert says(path, PROD(H[0])) == ("construction", key_of(H[0]), None, [])
    # what is left for a person: the two VOAs of s that nothing relates
    assert [p["problem"][:40] for p in rep["same_characters"]["problems"]] == [] and rep["same_characters"]["undecided"] == ["s"]
    assert T.run_script(*a, "--record-decisions", "--decisions", empty)["merged"] == []
    # the message of the check names commands that do it
    path2 = str(tmp_path / "two.db")
    database(path2, {"a": [("V1.1", [A11], "[0,1]"), ("V1.2", [U1_2], "[0,1]")]})
    (p,) = [p for p in check(path2)[1]["problems"] if "merge them" in p["problem"]]
    assert "--merge-stored-twice" in p["problem"] and "--record-decisions" in p["problem"]


def test_f4_an_identity_recorded_later_restates_a_decision(tmp_path):
    path = str(tmp_path / "rcft.db")
    # U1(2) is A1,1's VOA by a person's decision, in a database without the identity; G2,1 by another decision
    voa, vec = database(path, {"a": [("V1.1", [A11, (U1_2, "decision", "a person: before the identity was recorded (test)", []),
                                              (G21, "decision", "a person: G2,1 (test)", [], 1)], "[0,1]")]})
    c = sqlite3.connect(path)
    c.execute("DELETE FROM identity_side WHERE identity_id = ?", (ID,))
    c.execute("DELETE FROM identity WHERE id = ?", (ID,))
    c.commit()
    assert check(path)[0] == 0
    admin("rcft", "identities", "--rcft", path, "--record")  # the identity is recorded
    assert any("weaker statement than what is known" in p for p in problems(path))
    a = T.script_args(tmp_path, path)
    rep = T.run_script(*a, "--record-decisions", "--decisions", T.decisions_file(tmp_path, [], "empty.json"))
    (r,) = rep["restated"]  # every changed statement, with what it said
    assert r["said"] == {"how": "decision", "same_as": key_of(A11), "reason": "a person: before the identity was recorded (test)"}
    assert r["says"] == {"how": "identity", "same_as": key_of(A11), "identities": [ID]}
    # the decision's text is no longer in a row: it is in the report and in archive.db, in full
    (l,) = rep["links_dropped"]
    assert l["reason"] == "a person: before the identity was recorded (test)" and {l["a"], l["b"]} == {key_of(A11), key_of(U1_2)}
    ar = sqlite3.connect(str(tmp_path / "archive.db"))
    assert "before the identity was recorded" in ar.execute("SELECT deleted FROM merge_log ORDER BY id DESC LIMIT 1").fetchone()[0]
    assert says(path, U1_2) == ("identity", key_of(A11), None, [ID])
    assert says(path, G21) == ("decision", key_of(U1_2), "a person: G2,1 (test)", [])  # untouched: still about G2,1 and U1(2)
    assert check(path)[0] == 0


# ================================================================ f5

def pend(c, vec, spec, name="x"):
    c.execute("INSERT INTO pending_construction (content_key, vector_id, spec, name, name_tex, family, row_map, first_seen, source) "
              "VALUES (?, ?, ?, ?, NULL, 'affine', '[0]', '2000-01-01T00:00:00', 'the first source (test)')", (key_of(spec), vec, canon(spec), name))


def test_f5_a_pending_row_goes_only_where_its_construction_is_placed(tmp_path):
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"a": [("V1.1", [A11], "[0,1]")], "b": [("V2.1", [F41], "[0,1]")], "free": []})
    c = T.connect(path)
    with c:
        pend(c, vec["a"], U1_2, "U1(2)")
        pend(c, vec["a"], G21, "G2,1")
        pend(c, vec["b"], G21, "G2,1")
    # placed on a: its pending row there goes, and is reported in full (first_seen and source are in no other row)
    report = {"added": {}}
    with c:
        act, _ = T.place(path, c, "a", U1_2, "", report)
    assert act == "attach" and report["pending_placed"] == [
        {"content_key": key_of(U1_2), "vector": "a", "name": "U1(2)", "first_seen": "2000-01-01T00:00:00", "source": "the first source (test)",
         "row_map": [0], "placed_as": "a construction of V1.1"}]
    # G2,1 is pending on a AND on b: it is placed on neither (guards against: placing it on one vector deleted the row of
    # the other without a word)
    voa_g = T.plan_voa(G21)
    cons, occ = U.Constructions(c, [voa_g], path), U.Occupied(c, T.args_for(path))
    for v in ("a", "b", "free"):
        act, why = U.landing(cons, occ, vec[v], "key-" + v, v, voa_g, {})
        assert act == "blocked" and "is pending on" in why and "a person must decide" in why
    assert c.execute("SELECT COUNT(*) FROM pending_construction WHERE content_key = ?", (key_of(G21),)).fetchone()[0] == 2
    # once a person has removed one of the two rows, the other can be placed
    with c:
        c.execute("DELETE FROM pending_construction WHERE content_key = ? AND vector_id = ?", (key_of(G21), vec["b"]))
    assert U.landing(cons, occ, vec["a"], "key-a", "a", voa_g, {})[0] == "pending"


def test_f5_an_invariant_with_another_stored_value_is_a_conflict(tmp_path):
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"w": [("V24.1", [H[0]]), ("V24.2", [H[1]])]})
    c = T.connect(path)
    with c:
        relate(c, vec["w"], [voa["V24.1"], voa["V24.2"]], v1={voa["V24.1"]: "WRONG,1", voa["V24.2"]: V1S[1]})
    stored = c.execute("SELECT value, source FROM voa_invariant WHERE voa_id = ?", (voa["V24.1"],)).fetchone()
    a = T.script_args(tmp_path, path)
    groups = {"H0": ([H[0]], V1S[0], None), "H1": ([H[1]], V1S[1], None)}
    rec = T.decisions_file(tmp_path, [T.record("w", groups, [T.BY_V1(["H0", "H1"])])], "rec.json")
    before = M.digest(path)
    # the record says another V_1 than the tables: refused, reported, nothing overwritten (guards against: INSERT OR REPLACE)
    rep = T.run_script(*a, "--record-decisions", "--decisions", rec, ok=(1,))
    (conflict,) = rep["invariant_conflicts"]
    assert conflict["vector"] == "w" and conflict["conflicts"][0]["stored"]["value"] == "WRONG,1" and conflict["conflicts"][0]["recorded"]["value"] == V1S[0]
    assert M.digest(path) == before and c.execute("SELECT value, source FROM voa_invariant WHERE voa_id = ?", (voa["V24.1"],)).fetchone() == stored
    # a construction that arrives on the vector meets the same conflict: pending, with the conflict, nothing overwritten
    groups3 = dict(groups, H2=([H[2]], V1S[2], None))
    rec3 = T.decisions_file(tmp_path, [T.record("w", groups3, [T.BY_V1(["H0", "H1", "H2"])])], "rec3.json")
    report = {"added": {}}
    with c:
        act, occ = T.place(path, c, "w", H[2], rec3, report)
    assert act == "pending" and "another value" in json.dumps(occ.report()["pending"])
    assert c.execute("SELECT value FROM voa_invariant WHERE voa_id = ?", (voa["V24.1"],)).fetchone() == ("WRONG,1",)
    with pytest.raises(RuntimeError, match="nothing is overwritten"):  # the writer itself refuses, whoever calls it
        U.write_relations(c, vec["w"], {"invariants": [{"voa": "V24.1", "kind": "v1", "value": V1S[0], "source": "s"}]}, {"V24.1": voa["V24.1"]}, {})
    # the record names the stored value it corrects: replaced, and the old row is in the report in full
    fixed = T.record("w", groups, [T.BY_V1(["H0", "H1"])])
    fixed["voas"][0]["v1_replaces"] = "WRONG,1"
    rec_fixed = T.decisions_file(tmp_path, [fixed], "fixed.json")
    rep = T.run_script(*a, "--record-decisions", "--decisions", rec_fixed)
    (r,) = rep["invariants_replaced"]
    assert r["voa"] == "V24.1" and r["replaced"] == {"value": stored[0], "source": stored[1]} and r["by"]["value"] == V1S[0]
    assert c.execute("SELECT value FROM voa_invariant WHERE voa_id = ?", (voa["V24.1"],)).fetchone() == (V1S[0],)
    ar = sqlite3.connect(str(tmp_path / "archive.db"))
    assert "WRONG,1" in ar.execute("SELECT deleted FROM merge_log ORDER BY id DESC LIMIT 1").fetchone()[0]
    again = T.run_script(*a, "--record-decisions", "--decisions", rec_fixed)  # the same value: nothing to do
    assert "invariants_replaced" not in again and again["added"].get("invariants", 0) == 0


def test_f5_a_relation_that_a_larger_one_replaces_is_reported_in_full(tmp_path):
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"w": [("V24.1", [H[0]]), ("V24.2", [H[1]])]})
    c = T.connect(path)
    with c:
        relate(c, vec["w"], [voa["V24.1"], voa["V24.2"]], v1={voa["V24.1"]: V1S[0], voa["V24.2"]: V1S[1]}, reference="the first reference (test)")
    old = c.execute("SELECT evidence, reference, decided_by, decided_at FROM vector_relation").fetchone()
    groups = {f"H{i}": ([H[i]], V1S[i], None) for i in range(3)}
    rec = T.decisions_file(tmp_path, [T.record("w", groups, [T.BY_V1(["H0", "H1", "H2"])])], "rec.json")
    report = {"added": {}}
    with c:
        act, _ = T.place(path, c, "w", H[2], rec, report)
    assert act == "new" and c.execute("SELECT COUNT(*) FROM vector_relation").fetchone()[0] == 1
    (r,) = report["relations_replaced"]
    assert r["replaced"]["members"] == ["V24.1", "V24.2"] and r["replaced"]["vector"] == "w" and r["by_a_relation_over"] == ["(new)", "V24.1", "V24.2"]
    assert (r["replaced"]["evidence"], r["replaced"]["reference"], r["replaced"]["decided_by"], r["replaced"]["decided_at"]) == old
    assert check(path, "--decisions", rec)[0] == 0


def bootstrap_plan(space, vectors):
    return {"code_version": "test", "skipped": [], "results": [{
        "mergeable": True, "blocked": [], "method": "bootstrap", "result_id": 7, "atlas_id": "T-1", "c": "16", "md_key": "md", "algo_version": "test",
        "params_hash": "", "space": {"content_key": space, "lambda": [], "chi": [], "resonant": [], "a_to_p": [], "principal": []},
        "vectors": [{"verdict": "consistent", "content_key": U.vector_key(space, a), "a": a, "status": "identified" if specs else "open",
                     "orbit_size": 1, **({"voas": [dict(T.plan_voa(s), row_map=[0, 1]) for s in specs]} if specs else {})} for a, specs in vectors]}]}


def test_f5_allow_delete_reports_every_row_that_goes_with_a_vector(tmp_path, monkeypatch, capsys):
    path = str(tmp_path / "rcft.db")
    database(path, {"a": [("V1.1", [A11], "[0,1]")]})
    a = T.script_args(tmp_path, path)
    snap = tmp_path / "snapshots" / "snapshot.db"
    snap.parent.mkdir(parents=True)
    q = sqlite3.connect(snap)  # a stand-in for a snapshot: its plan is given below (plan_of), its content is not read
    q.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    q.commit()
    q.close()
    plans = [bootstrap_plan("space-f5", [([1], [H[0], H[1]]), ([2], [F41])])]
    monkeypatch.setattr(U, "plan_of", lambda s, args: plans[0])
    decisions = T.decisions_file(tmp_path, [{"vector": "x", "vector_key": U.vector_key("space-f5", [1]), "relations": [T.BY_V1(["H0", "H1"])],
                                             "voas": [{"id": f"H{i}", "v1": V1S[i], "rows": [{"label": f"H{i}", "key": key_of(H[i])}]} for i in range(2)]}])
    assert run_main(monkeypatch, *a, "--snapshot", snap, "--decisions", decisions) == 0
    capsys.readouterr()
    c = T.connect(path)
    (vid, vlabel) = c.execute("SELECT id, label FROM character_vector WHERE content_key = ?", (U.vector_key("space-f5", [1]),)).fetchone()
    assert c.execute("SELECT COUNT(*) FROM vector_relation WHERE vector_id = ?", (vid,)).fetchone()[0] == 1
    with c:
        pend(c, vid, G21, "G2,1")
    relation = c.execute("SELECT evidence, reference, decided_by FROM vector_relation WHERE vector_id = ?", (vid,)).fetchone()
    # a later result of the space no longer has the vector [1]; --allow-delete deletes it
    plans[0] = bootstrap_plan("space-f5", [([2], [F41])])
    plans[0]["results"][0]["result_id"] = 8
    assert run_main(monkeypatch, *a, "--snapshot", snap, "--decisions", decisions, "--allow-delete") == 0
    rep = json.loads(capsys.readouterr().out)
    assert rep["deleted"]["vectors"] == 1 and rep["deleted"]["voas_left_without_vector"] == [{"vector": vlabel, "voas": ["V16.1", "V16.2"]}]
    # (guards against: the relation, with its evidence, and the pending row were deleted and the report did not name them)
    (gone,) = rep["deleted"]["rows_of_deleted_vectors"]
    assert gone["vector"] == vlabel and [(r["voa"], r["row_map"]) for r in gone["realizations"]] == [("V16.1", [0, 1]), ("V16.2", [0, 1])]
    (rel,) = gone["relations"]
    assert rel["members"] == ["V16.1", "V16.2"] and (rel["evidence"], rel["reference"], rel["decided_by"]) == relation and rel["status"] == "different"
    (p,) = gone["pending"]
    assert (p["content_key"], p["name"], p["first_seen"], p["source"]) == (key_of(G21), "G2,1", "2000-01-01T00:00:00", "the first source (test)")
    # ... and archive.db keeps the same, in full
    ar = sqlite3.connect(str(tmp_path / "archive.db"))
    logged = json.loads(ar.execute("SELECT deleted FROM merge_log ORDER BY id DESC LIMIT 1").fetchone()[0])
    assert logged["rows_of_deleted_vectors"] == rep["deleted"]["rows_of_deleted_vectors"]
    assert c.execute("SELECT COUNT(*) FROM voa").fetchone()[0] == 4  # no VOA is deleted
    assert c.execute("SELECT COUNT(*) FROM voa_invariant").fetchone()[0] == 2  # nor what is known of them


def test_f5_merging_voas_reports_what_it_removes(tmp_path):
    path = str(tmp_path / "rcft.db")
    # three VOAs recorded as different, two of which a person then calls one VOA elsewhere: here V1.2 is merged into V1.1
    # (one construction), and V1.2 has a reference, a relation with V2 and an invariant equal to V1.1's
    voa, vec = database(path, {"a": [("V1.1", [A11], "[0,1]"), ("V1.2", [SCE_A11], "[0,1]"), ("V1.3", [G21], "[0,1]")]})
    c = T.connect(path)
    with c:
        c.execute("UPDATE voa SET reference = 'a remark on V1.2 (test)' WHERE label = 'V1.2'")
        relate(c, vec["a"], [voa["V1.2"], voa["V1.3"]], v1={voa["V1.2"]: "A1,1", voa["V1.3"]: "G2,1"}, reference="r23 (test)")
        relate(c, vec["a"], [voa["V1.1"], voa["V1.3"]], v1={voa["V1.1"]: "A1,1"}, reference="r13 (test)")
    with c:
        out = U.merge_voas(c, path, voa["V1.1"], voa["V1.2"], {"how": "construction", "from": key_of(SCE_A11), "with": key_of(A11)}, "x")
    assert out["voa_row_removed"] == {"label": "V1.2", "reference": "a remark on V1.2 (test)", "primary_construction": key_of(SCE_A11)}
    (inv,) = out["invariants_equal_and_dropped"]
    assert (inv["voa"], inv["kind"], inv["value"], inv["kept"]["voa"]) == ("V1.2", "v1", "A1,1", "V1.1")
    assert "relations_removed" not in out  # both relations still have two members (V1.1 and V1.3)
    assert c.execute("SELECT reference FROM construction WHERE content_key = ?", (key_of(SCE_A11),)).fetchone() == ("a remark on V1.2 (test)",)
    assert sorted(r for (r,) in c.execute("SELECT reference FROM vector_relation")) == ["r13 (test)", "r23 (test)"]
    # a relation that is left with one member says nothing: removed, and reported in full
    path2 = str(tmp_path / "two.db")
    voa, vec = database(path2, {"a": [("V1.1", [A11], "[0,1]"), ("V1.2", [SCE_A11], "[0,1]")]})
    c = T.connect(path2)
    with c:
        relate(c, vec["a"], [voa["V1.1"], voa["V1.2"]], status="unknown")
        out = U.merge_voas(c, path2, voa["V1.1"], voa["V1.2"], {"how": "construction", "from": key_of(SCE_A11), "with": key_of(A11)}, "x")
    (gone,) = out["relations_removed"]
    assert gone["removed"]["status"] == "unknown" and gone["removed"]["members"] == ["V1.1", "V1.2"] and gone["removed"]["vector"] == "a"
    assert (gone["removed"]["decided_by"], gone["removed"]["decided_at"]) == ("test", "2000-01-30")
    assert c.execute("SELECT COUNT(*) FROM vector_relation").fetchone()[0] == 0


# ================================================================ f6

def test_f6b_a_second_result_of_a_space_is_not_dropped(tmp_path, monkeypatch, capsys):
    path = str(tmp_path / "rcft.db")
    database(path, {"a": [("V1.1", [F41], "[0,1]")]})
    a = T.script_args(tmp_path, path)
    # two results of one space. Vector [1]: A1,1 by the first, A1,1 as an extension AND G2,1 by the second. Vector [2]:
    # only the second names it. Vector [3]: the same construction by both.
    p1 = seed_plan(tmp_path, "p1.json", "space-f6", [([1], [A11]), ([3], [H[0]])])
    p2 = seed_plan(tmp_path, "p2.json", "space-f6", [([1], [SCE_A11, G21]), ([2], [H[1]]), ([3], [H[0]])], "classification")
    assert run_main(monkeypatch, *a, "--seed-plan", p1, p2) == 0
    rep = json.loads(capsys.readouterr().out)
    c = sqlite3.connect(path)
    on = lambda a_: [(n, how) for n, how in c.execute(
        "SELECT k.name, k.how FROM realization r JOIN construction k ON k.id = r.construction_id JOIN character_vector v ON v.id = r.vector_id "
        "WHERE v.content_key = ? ORDER BY k.id", (U.vector_key("space-f6", a_),))]
    # (guards against: only the first result was read; the extension, G2,1 and the vector [2] were dropped)
    assert on([1]) == [("A1,1", "defining"), ("A1,1", "construction")] and on([2]) == [("V(D4,12 A2,6)", "defining")] and on([3]) == [("V(A1,4^12)", "defining")]
    (p,) = c.execute("SELECT name, source FROM pending_construction").fetchall()  # G2,1: nothing says which VOA it is
    assert p[0] == "G2,1" and "seed" in p[1]
    (several,) = rep["several_results"]
    assert several["a"] == [1] and [x["name"] for x in several["constructions"]] == ["A1,1", "A1,1", "G2,1"]
    assert c.execute("SELECT completeness FROM character_space WHERE content_key = 'space-f6'").fetchone() == ("classification",)
    assert rep["same_characters"]["n_problems"] == 0
    # the same again: nothing to write
    assert run_main(monkeypatch, *a, "--seed-plan", p1, p2) == 0
    assert json.loads(capsys.readouterr().out).get("unchanged") == 1
    # the function itself: one result is itself; the order of the results is the order of the constructions
    one = json.loads(pathlib.Path(p1).read_text())["results"][0]
    assert U.combine_results([(None, "h", None, one)]) is one
    two = json.loads(pathlib.Path(p2).read_text())["results"][0]
    both = U.combine_results([(None, "h1", None, one), (None, "h2", None, two)])
    v1 = next(v for v in both["vectors"] if v["a"] == [1])
    assert [(x["name"], x.get("_from", 0)) for x in U.voas_of(v1)] == [("A1,1", 0), ("A1,1", 1), ("G2,1", 1)]
    assert one["vectors"][0].get("voas") and len(one["vectors"][0]["voas"]) == 1  # the results themselves are not changed


def test_f6a_the_report_of_the_other_groups_counts_what_it_leaves_out(tmp_path):
    found = [{"vector": f"v{i}", "space": "s", "voa": "X", "n_matches": 9, "n_groups": 8, "truncated": i == 0, "host": "h", "result_id": 1,
              "other": [{"name": f"other {i}.{j}", "canonical": "c", "kind": "k"} for j in range(7)]} for i in range(U.OTHER_GROUPS_LISTED + 3)]
    rep = U.other_groups_report(found, tmp_path, "stamp")
    assert rep["vectors"] == len(found) and rep["other_groups"] == 7 * len(found) and rep["list_truncated"]
    assert len(rep["list"]) == U.OTHER_GROUPS_LISTED and rep["vectors_not_listed"] == 3
    assert all(len(e["other"]) == U.OTHER_GROUPS_NAMES and e["other_not_listed"] == 2 for e in rep["list"])
    assert rep["groups_not_listed"] == 7 * len(found) - U.OTHER_GROUPS_NAMES * U.OTHER_GROUPS_LISTED and rep["identifications_truncated"] == 1
    full = json.loads(pathlib.Path(rep["full_list"]).read_text())  # nothing is left out of the file
    assert len(full["vectors"]) == len(found) and all(len(v["other"]) == 7 for v in full["vectors"])
    assert "NOT stored" in rep["note"] and "pending rows" in rep["to_store_them"]
    small = U.other_groups_report(found[:2], tmp_path, "small")
    assert not small["list_truncated"] or small["groups_not_listed"] == 4
    assert U.other_groups_report([], tmp_path, "none") is None


# ================================================================ f7

PRODUCT_MANUAL = {"kind": "c8", "recipe": {"kind": "product_manual", "manual": ["isolated", "683", "94/7", "106", "Ex(A3,3 D7,1)"], "blocks": ["A1,1"]}}
REFUSED_U1 = {"kind": "c8", "recipe": {"kind": "sce", "blocks": ["U1(16)"], "generators": [[4]]}}


def test_f7_the_group_of_a_manual_product_and_of_a_spec_without_a_name():
    out = json.loads(admin("charlib", "names", input=json.dumps([{"key": 0, "spec": PRODUCT_MANUAL}, {"key": 1, "spec": REFUSED_U1},
                                                                 {"key": 2, "spec": A11}])).stdout)["names"]
    assert (out[0]["name"], out[0]["current_group"]) == ("A1,1 x Ex(A3,3 x D7,1; Z4)", "Z4") and "current_group_undecided" not in out[0]
    # (guards against: current_group "Z4" for a spec whose name is refused)
    assert out[1]["name_tex"] is None and out[1]["current_group"] is None and out[1]["current_group_undecided"]
    assert out[2]["current_group"] is None and "current_group_undecided" not in out[2]  # no group, and decided


def test_f7_the_stored_group_is_checked_against_the_name(tmp_path):
    path = str(tmp_path / "rcft.db")
    database(path, {"a": [("V1.1", [PRODUCT_MANUAL], "[0]")], "b": [("V2.1", [A11], "[0,1]")]})
    c = sqlite3.connect(path)
    assert c.execute("SELECT name, current_group FROM construction ORDER BY id").fetchall() == [("A1,1 x Ex(A3,3 x D7,1; Z4)", "Z4"), ("A1,1", None)]
    groups = lambda: json.loads(admin("rcft", "groups", "--rcft", path, ok=(0, 1)).stdout)
    whys = lambda: [f["why"] for f in groups()["failures"]["current_group"]]
    assert not any("name" in w for w in whys())
    # the state guarded against: the name writes Z4 and the column is NULL. The check by the name does not ask the
    # function that computes the group, so it finds what that function forgets
    c.execute("UPDATE construction SET current_group = NULL")
    c.commit()
    assert "the name writes a group and no group is stored" in whys()
    c.execute("UPDATE construction SET current_group = 'Z2' WHERE name LIKE '%Ex(%'")  # a smaller group than the name writes
    c.commit()
    assert "the order of the groups the name writes does not divide the order of the stored group" in whys()
    c.execute("UPDATE construction SET current_group = 'Z8' WHERE name LIKE '%Ex(%'")  # a larger one: every part of the name is written out
    c.commit()
    assert "the name writes every extension, and the order of its groups is not the order of the stored group" in whys()


# ================================================================ f8

def test_f8_the_trigger_holes_are_closed(tmp_path):
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"a": [("V1.1", [A11, (SCE_A11, "construction", None, [])], "[0,1]"), ("V1.2", [G21], "[0,1]")],
                               "b": [("V2.1", [F41], "[0,1]"), ("V2.2", [H[0]], "[0,1]")]})
    c = T.connect(path)
    with c:
        U.retire(c, "voa", "V9.9", "k-retired", None, "retired (test)")
        pend(c, vec["a"], H[1], "pending")
        relate(c, vec["a"], [voa["V1.1"], voa["V1.2"]])
    before = M.digest(path)
    cid = dict(c.execute("SELECT content_key, id FROM construction"))

    def refused(sql, args=(), match=None):
        with pytest.raises(sqlite3.IntegrityError, match=match):
            with c:
                c.execute(sql, args)
        assert M.digest(path) == before, sql

    cols = "id, content_key, spec, name, name_tex, family, current_group, voa_id, how, reason, reference, same_as"
    row = list(c.execute(f"SELECT {cols} FROM construction WHERE id = ?", (cid[key_of(G21)],)).fetchone())
    # REPLACE of a construction with another VOA (guards against: committed, and V2.1 had two vectors)
    moved = row[:7] + [voa["V2.1"], "decision", "x", None, cid[key_of(F41)]]
    refused(f"INSERT OR REPLACE INTO construction ({cols}) VALUES ({', '.join('?' * 12)})", moved, "never replaced")
    refused(f"REPLACE INTO construction ({cols}) VALUES ({', '.join('?' * 12)})", moved, "never replaced")
    refused(f"INSERT OR REPLACE INTO construction ({cols}) VALUES ({', '.join('?' * 12)})", [None] + moved[1:], "never replaced")  # by its content key
    # the same move by UPDATE
    refused("UPDATE construction SET voa_id = ?, how = 'decision', reason = 'x', same_as = ? WHERE id = ?", (voa["V2.1"], cid[key_of(F41)], cid[key_of(G21)]))
    # a live VOA takes a retired label (guards against: the trigger was BEFORE INSERT only)
    refused("UPDATE voa SET label = 'V9.9' WHERE label = 'V1.2'", (), "never change")
    refused("INSERT OR REPLACE INTO voa (id, label, c, primary_construction) VALUES (?, 'V1.2', '1', ?)", (voa["V1.2"], cid[key_of(G21)]), "never replaced")
    refused("UPDATE retired_label SET label = 'V1.2' WHERE label = 'V9.9'", (), "never change")
    refused("INSERT OR REPLACE INTO retired_label (label, kind, replaced_by, content_key, reason, retired_at) VALUES ('V9.9', 'voa', NULL, 'k', 'again', 't')", (), "never replaced")
    # a member of a relation moved to a VOA of another vector
    refused("UPDATE vector_relation_member SET voa_id = ? WHERE voa_id = ?", (voa["V2.1"], voa["V1.2"]), "not a VOA of the relation's vector")
    refused("UPDATE vector_relation SET vector_id = ?", (vec["b"],), "stays on its vector")
    # content keys crossing the two disjoint tables, in both directions
    refused("UPDATE pending_construction SET content_key = ?", (key_of(A11),), "never change")
    refused("UPDATE construction SET content_key = ? WHERE id = ?", (key_of(H[1]), cid[key_of(G21)]), "never change")
    refused("UPDATE pending_construction SET vector_id = ?", (vec["b"],), "never change")
    # same_as: only a construction of the same VOA, never itself, none for the defining one
    refused("UPDATE construction SET same_as = ? WHERE id = ?", (cid[key_of(F41)], cid[key_of(SCE_A11)]))
    refused("UPDATE construction SET same_as = id WHERE id = ?", (cid[key_of(SCE_A11)],))
    refused("UPDATE construction SET same_as = NULL WHERE id = ?", (cid[key_of(SCE_A11)],))
    refused("UPDATE construction SET same_as = ? WHERE id = ?", (cid[key_of(SCE_A11)], cid[key_of(A11)]))


def test_f8_the_legal_sequences_of_the_tools_still_pass(tmp_path):
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"a": [("V1.1", [A11], "[0,1]"), ("V1.2", [SCE_A11], "[0,1]"), ("V1.3", [G21], "[0,1]")], "free": []})
    c = T.connect(path)
    with c:  # everything the tools do to these tables, in one transaction each
        relate(c, vec["a"], [voa["V1.2"], voa["V1.3"]], v1={voa["V1.2"]: "A1,1", voa["V1.3"]: "G2,1"})
        pend(c, vec["a"], U1_2, "U1(2)")
    with c:  # a merge of VOAs: constructions move (UPDATE voa_id), members move (UPDATE voa_id), a VOA row goes, its label is retired
        U.merge_voas(c, path, voa["V1.1"], voa["V1.2"], {"how": "construction", "from": key_of(SCE_A11), "with": key_of(A11)}, "x")
    report = {"added": {}}
    with c:  # a pending construction placed: the pending row goes, the construction row comes, the chain is restated, names
        T.place(path, c, "a", U1_2, "", report)
        U.restate_voas(c, path, [voa["V1.1"]], report)
        U.apply_names(c, path)
    with c:  # the primary construction changes; a status and a name are updated; a relation is replaced by a larger one
        c.execute("UPDATE voa SET primary_construction = (SELECT id FROM construction WHERE content_key = ?) WHERE id = ?", (key_of(SCE_A11), voa["V1.1"]))
        c.execute("UPDATE construction SET name = name, reference = 'r' WHERE voa_id = ?", (voa["V1.1"],))
        c.execute("UPDATE pending_construction SET name = name")
        c.execute("UPDATE retired_label SET replaced_by = replaced_by, reason = reason || ' (more)'")
        c.execute("UPDATE vector_relation SET evidence = evidence")
    with c:  # a VOA without a vector gets one (a deleted vector's VOA on a free vector)
        c.execute("DELETE FROM vector_relation_member")
        c.execute("DELETE FROM vector_relation")
        c.execute("DELETE FROM realization WHERE construction_id IN (SELECT id FROM construction WHERE voa_id = ?)", (voa["V1.3"],))
        c.execute("INSERT INTO realization (construction_id, vector_id, row_map) SELECT id, ?, '[0,1]' FROM construction WHERE voa_id = ?", (vec["free"], voa["V1.3"]))
    assert check(path)[0] == 0 and c.execute("PRAGMA foreign_key_check").fetchall() == []


def schema_of(con, only=None):
    q = "SELECT type, name, tbl_name, sql FROM sqlite_master WHERE name NOT LIKE 'sqlite_%'"
    return {(t, n): (tbl, sql) for t, n, tbl, sql in con.execute(q) if only is None or tbl in only}


def test_f8_a_migrated_file_has_the_schema_of_a_fresh_one(tmp_path):
    rcft, archive = M.schema7(tmp_path)
    code, rep = M.migrate(rcft, archive, "--decisions", M.decisions(tmp_path))
    assert rep["migrated"]
    fresh = sqlite3.connect(":memory:")
    fresh.executescript((ROOT / "schema" / "rcft.sql").read_text())
    got, want = schema_of(sqlite3.connect(rcft)), schema_of(fresh)
    assert set(got) == set(want)  # every table, index, view and trigger, and no other
    made = {"voa", "construction", "realization", "identity", "identity_side", "construction_identity", "vector_relation",
            "vector_relation_member", "voa_invariant", "pending_construction", "retired_label", "voa_shown", "voa_vector"}
    diff = [k for k in want if want[k][0] in made and got[k] != want[k]]
    assert diff == []  # what the migration makes is the text of schema/rcft.sql, object by object
    assert sum(1 for t, _ in want if t == "trigger") == 17
    # the tables the migration does not touch are those of the schema-7 file (their text is the schema-7 one)
    seven = sqlite3.connect(":memory:")
    seven.executescript((ROOT / "tests" / "golden" / "schema" / "rcft-7.sql").read_text())
    old = schema_of(seven)
    assert [k for k in got if got[k][0] not in made and k in old and got[k] != old[k]] == []


# ================================================================ f9

def test_f9_the_migration_does_not_take_a_trial_identity_table(tmp_path, monkeypatch):
    rcft, archive = M.schema7(tmp_path)
    before = M.digest(rcft)
    # a trial table: the built-in one with an "identity" nobody proved (guards against: the migration ran with it, exit 0,
    # and wrote it into the table `identity` as a proven identity)
    table = json.loads((ROOT / "data" / "voa" / "identities.json").read_text())
    table["identities"].append({"id": "trial-not-proven", "statement": "G2,1 = F4,1 (a trial, FALSE)", "basis": "theorem", "reference": "none: a trial table",
                                "sides": [{"name": "G2,1", "spec": G21}, {"name": "F4,1", "spec": F41}]})
    trial = tmp_path / "trial.json"
    trial.write_text(json.dumps(table))
    monkeypatch.setenv("VOA_IDENTITIES", str(trial))
    r = subprocess.run([str(ADMIN), "rcft", "migrate-voas", "--rcft", rcft, "--archive", archive, "--decisions", M.decisions(tmp_path)],
                       capture_output=True, text=True)
    assert r.returncode != 0 and "VOA_IDENTITIES" in r.stderr and M.version(rcft) == "7" and M.digest(rcft) == before
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "migrate-schema8.py"), "--rehearse", str(tmp_path / "reh"), "--rcft", rcft,
                        "--archive", archive, "--decisions", M.decisions(tmp_path)], capture_output=True, text=True)
    assert r.returncode != 0 and "VOA_IDENTITIES" in r.stderr and not (tmp_path / "reh").exists()
    monkeypatch.delenv("VOA_IDENTITIES")
    code, rep = M.migrate(rcft, archive, "--decisions", M.decisions(tmp_path))
    assert rep["migrated"]
    c = sqlite3.connect(rcft)  # the identities of the database are those built into voa-admin
    assert c.execute("SELECT COUNT(*) FROM identity WHERE id = 'trial-not-proven'").fetchone()[0] == 0
    assert json.loads(admin("rcft", "identities", "--rcft", rcft).stdout)["equal"]


def test_f9_the_label_of_a_stored_twice_row_that_goes_to_pending(tmp_path):
    rcft, archive = M.schema7(tmp_path)
    # V1.5 was retired as stored twice with V1.2 (U1(2)); the construction archived for it is G2,1 here, which nothing
    # links to V1.2 today (e.g. a row merged when two forms agreed that no longer agree)
    c = sqlite3.connect(rcft)
    c.execute("UPDATE retired_label SET content_key = ? WHERE label = 'V1.5'", (key_of(G21),))
    c.commit()
    c.close()
    a = sqlite3.connect(archive)
    old = json.loads(a.execute("SELECT algo_versions FROM provenance WHERE method = 'stored-twice'").fetchone()[0])
    a.execute("UPDATE provenance SET content_key = ?, algo_versions = ? WHERE method = 'stored-twice'",
              (key_of(G21), json.dumps(dict(old, construction=G21, name="G2,1", same_construction=False), separators=(",", ":"), sort_keys=True)))
    a.commit()
    a.close()
    before = str(tmp_path / "before.db")
    sqlite3.connect(rcft).execute("VACUUM INTO ?", (before,))
    code, rep = M.migrate(rcft, archive, "--decisions", M.decisions(tmp_path))
    assert rep["migrated"] and rep["from_archive"]["stored_twice"]["pending"] == 1
    c = sqlite3.connect(rcft)
    assert c.execute("SELECT name FROM pending_construction WHERE content_key = ?", (key_of(G21),)).fetchall() == [("G2,1",)]
    # the label does not say what the tables do not: replaced_by is taken away, the reason keeps what it was, the report lists it
    replaced_by, reason = c.execute("SELECT replaced_by, reason FROM retired_label WHERE label = 'V1.5'").fetchone()
    assert replaced_by is None and reason.startswith("stored twice: one construction with V1.2") and "[schema 8: its construction G2,1 is pending" in reason
    (un,) = rep["from_archive"]["retired_labels_without_a_voa"]
    assert un["label"] == "V1.5" and un["replaced_by_was"] == "V1.2" and un["voa_now"] == "V1.1"
    # (guards against: replaced_by stayed, and same-characters failed after the commit)
    assert check(rcft, "--decisions", M.decisions(tmp_path))[0] == 0
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "compare-schema7-8.py"), "--schema7", before, "--schema8", rcft, "--archive", archive],
                       capture_output=True, text=True)
    out = json.loads(r.stdout)
    assert r.returncode == 0, json.dumps(out)[:1500]
    assert any("replaced_by taken away" in e["why"] for e in out["tables"]["retired_label"]["explained"])
    # when a person's decision places the construction, the label follows it
    c.close()
    c = T.connect(rcft)
    vkey = c.execute("SELECT content_key FROM character_vector WHERE label = 'a'").fetchone()[0]
    dec = T.decisions_file(tmp_path, [{"vector": "a", "vector_key": vkey, "relations": [], "voas": [
        {"id": "X", "rows": [{"label": "V1.1", "key": key_of(A11)}, {"label": "new", "key": key_of(G21)}],
         "same": {"how": "decision", "reference": "a person: G2,1 here (test)"}}]}], "place.json")
    rep = T.run_script(*T.script_args(tmp_path, rcft), "--record-decisions", "--decisions", dec)
    assert [p["as"] for p in rep["placed"]] == ["attach"] and rep["retired_labels_repointed"] == [{"label": "V1.5", "replaced_by": "V1.1", "content_key": key_of(G21)}]
    assert c.execute("SELECT replaced_by FROM retired_label WHERE label = 'V1.5'").fetchone() == ("V1.1",)
    assert rep["same_characters"]["ok"]


def test_f9_another_spec_of_a_voa_without_a_vector(tmp_path):
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"a": [("V1.1", [A11], "[0,1]")], "b": [("V2.1", [F41], "[0,1]")], "free": []})
    c = T.connect(path)
    with c:  # the vector of V1.1 was deleted (--allow-delete): the VOA stays, without a vector
        c.execute("DELETE FROM realization WHERE vector_id = ?", (vec["a"],))
        c.execute("DELETE FROM character_vector WHERE id = ?", (vec["a"],))
    stored, other = T.plan_voa(A11), T.plan_voa(SCE_A11)
    cons, occ = U.Constructions(c, [stored, other], path), U.Occupied(c, T.args_for(path))
    assert U.landing(cons, occ, vec["free"], "key-free", "free", stored, {})[0] == "realize"
    # another spec of the same VOA on the same free vector: a further construction of it (guards against: blocked)
    act, entry = U.landing(cons, occ, vec["free"], "key-free", "free", other, {})
    assert act == "attach" and (entry["as"], entry["how"], entry["with"]) == ("V1.1", "construction", key_of(A11))
    # on a vector that carries other VOAs a person must decide, for the stored spec and for the other alike
    for v in (stored, other):
        act, why = U.landing(cons, occ, vec["b"], "key-b", "b", v, {})
        assert act == "blocked" and "no vector" in why and "a person must decide" in why
    report = {"added": {}}
    with c:
        assert U.place(c, cons, occ, vec["free"], "key-free", "free", "24", other, {}, report) == "attach"
        assert U.place(c, cons, occ, vec["free"], "key-free", "free", "24", stored, {}, report) == "realize"
    assert check(path)[0] == 0 and says(path, SCE_A11) == ("construction", key_of(A11), None, [])


def test_f9_primary_takes_a_key_not_a_pattern(tmp_path):
    path = str(tmp_path / "rcft.db")
    voa, vec = database(path, {"a": [("V1.1", [A11, (SCE_A11, "construction", None, [])], "[0,1]")]})
    a = T.script_args(tmp_path, path)
    for pattern in ("%", "_" * 64, key_of(SCE_A11)[:8] + "%", "zz"):  # (guards against: '%' matched every construction, '_' any digit)
        r = subprocess.run([sys.executable, str(ROOT / "scripts" / "update-rcft-db.py"), *a, "--primary", f"V1.1={pattern}"], capture_output=True, text=True)
        assert r.returncode != 0 and "content key" in r.stderr, pattern
    c = sqlite3.connect(path)
    assert c.execute("SELECT c.content_key FROM voa v JOIN construction c ON c.id = v.primary_construction").fetchone() == (key_of(A11),)
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "update-rcft-db.py"), *a, "--primary", f"V1.1={key_of(SCE_A11)[:12].upper()}"], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-800:]
    assert c.execute("SELECT c.content_key FROM voa v JOIN construction c ON c.id = v.primary_construction").fetchone() == (key_of(SCE_A11),)
