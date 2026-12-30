#!/usr/bin/env bash
# Seeding the known VOAs (scripts/seed-known-voas.py) on three data, with the catalogue of a smoke-test work directory
# (tests/e2e/smoke.sh): B03-00019 (the datum of the Ising model), the rank-one datum B01-00000, and B06-00001
# (SU(2)_16 D at c = 8/3: its three Aut images are one orbit, stored once).
#   1. the seed plan merged into fresh databases. Expected:
#      - 3.16.a.1o2: classification, one classified vector, M(4,3);
#      - the rank-one datum: classification at c = 8 (V_E8, classified), c = 16 (one classified vector with two VOAs,
#        V_E8^2 and V_D16+) and c = 24 (30 vectors, 71 VOAs, J = N = 0 identified, the other 29 classified);
#      - 3.16.a.33o2: partial, identified vectors only;
#   2. applying the plan again leaves rcft.db byte-identical;
#   3. the bootstrap of B03-00019@33/2 (the smoke test's snapshot) then merges: every seeded vector is among its
#      consistent vectors (no refused deletion), and the space becomes `bootstrap`;
#   4. several VOAs on one vector (rcft.db schema 8): the holomorphic VOAs are stored by the recorded decisions
#      (data/voa/same-characters.json, built into voa-admin), each vector with one relation over all its VOAs (2 to 7)
#      and their V_1; without a decision the constructions are rows of pending_construction, not VOAs and not called
#      the same VOA; --record-decisions places them; --accept-on-occupied stores them and the check fails until the
#      relations are written; `rcft same-characters`, `rcft counts` (42 vectors with a VOA, 84 VOAs, 84 constructions),
#      `rcft names`, `rcft groups`;
#   5. a construction that a recorded decision calls one VOA with a stored one: a construction of that VOA with
#      how = 'decision' and the reason (false mathematics, on a scratch copy: the bookkeeping only).
#   tests/e2e/rcft-seed.sh WORK     env: BIN (default build/release/bin), PYTHON (python3)
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
SRC=$(cd "${1:?usage: rcft-seed.sh WORK (a tests/e2e/smoke.sh work directory)}" && pwd)
BIN=$(cd "${BIN:-$ROOT/build/release/bin}" && pwd)
PY=${PYTHON:-python3}
export PATH=$BIN:$PATH VOA_ADMIN=$BIN/voa-admin
W=$SRC/seed-test
rm -rf "$W"
mkdir -p "$W"
cd "$W"
fail() { echo "FAIL: $*"; exit 1; }
"$PY" - "$SRC/db/mtc.json" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))
json.dump({"meta": d["meta"], "records": [r for r in d["records"] if r["atlas_id"] in ("B03-00019", "B01-00000", "B06-00001")]},
          open("mtc.json", "w"))
PY
CAT=$SRC/db/catalogue/current.db
COMMON=(--rcft "$W/rcft.db" --archive "$W/archive.db" --charlib-cache "")
"$PY" "$ROOT/scripts/seed-known-voas.py" --catalogue "$CAT" --mtc mtc.json --out-dir seed --jobs 2 --shards 4 --apply -- "${COMMON[@]}" \
    > s1.out 2> s1.err || { tail -5 s1.err; fail "seed-known-voas.py"; }
"$PY" - "$W" <<'PY' || fail "seeded contents"
import sqlite3, sys
W = sys.argv[1]
c = sqlite3.connect(W + "/rcft.db")
sp = {l: (cm, [(st, a) for st, a in c.execute("SELECT status, a FROM character_vector WHERE space_id = ?", (i,))])
      for i, l, cm in c.execute("SELECT id, label, completeness FROM character_space")}
nvoa = lambda l: c.execute("SELECT COUNT(DISTINCT k.voa_id) FROM realization r JOIN construction k ON k.id = r.construction_id "
                           "JOIN character_vector v ON v.id = r.vector_id JOIN character_space s ON s.id = v.space_id WHERE s.label = ?",
                           (l,)).fetchone()[0]
ok = True
def want(cond, what):
    global ok
    print(("ok   " if cond else "FAIL ") + what)
    ok = ok and cond
want(sp["3.16.a.1o2"][0] == "classification" and [s for s, _ in sp["3.16.a.1o2"][1]] == ["classified"], "Ising: classification, 1 classified vector")
want(sp["1.1.a.8"][0] == "classification" and [s for s, _ in sp["1.1.a.8"][1]] == ["classified"], "c = 8: V_E8 classified")
want(sp["1.1.a.16"][0] == "classification" and len(sp["1.1.a.16"][1]) == 1 and nvoa("1.1.a.16") == 2, "c = 16: one vector, two VOAs")
v24 = sp["1.1.a.24"][1]
want(sp["1.1.a.24"][0] == "classification" and len(v24) == 30 and nvoa("1.1.a.24") == 71
     and [s for s, a in v24 if a == "[0]"] == ["identified"] and sum(s == "classified" for s, _ in v24) == 29,
     "c = 24: 30 vectors, 71 VOAs, N = 0 identified")
want(sp["3.16.a.33o2"][0] == "partial" and all(s == "identified" for s, _ in sp["3.16.a.33o2"][1]), "33/2: partial, identified")
su = [(a, n) for a, n in c.execute("SELECT v.a, v.orbit_size FROM character_vector v JOIN character_space s ON s.id = v.space_id "
                                   "WHERE s.label = '6.9.a.8o3'")]
want(("[0,0,3]", 3) in su, "8/3: one vector per Aut orbit; SU(2)_16 D is [0,0,3] with orbit size 3, not its images (got %s)" % su)
sys.exit(0 if ok else 1)
PY
H1=$(sha256sum < rcft.db)
"$PY" "$ROOT/scripts/update-rcft-db.py" --seed-plan seed/seed-*.plan.json --catalogue "$CAT" --mtc mtc.json "${COMMON[@]}" > s2.json 2> s2.err ||
    fail "the second seed merge"
[ "$(sha256sum < rcft.db)" = "$H1" ] || fail "re-applying the seed changed rcft.db"
echo "seed again: rcft.db byte-identical"
SNAP=$(ls "$SRC"/db/snapshots/*.db | head -1)
cp "$SNAP" snap.db
OTHERS=$("$PY" -c "import sqlite3, sys; print(' '.join(a + '@' + c for a, c in sqlite3.connect(sys.argv[1]).execute('SELECT m.atlas_id, t.c FROM target t JOIN mtc m ON m.id = t.mtc_id') if a + '@' + c != 'B03-00019@33/2'))" snap.db)
"$PY" "$ROOT/scripts/update-rcft-db.py" --snapshot snap.db --skip-target $OTHERS --catalogue "$CAT" --mtc mtc.json "${COMMON[@]}" > b1.json 2> b1.err ||
    fail "the bootstrap merge"
"$PY" - "$W" <<'PY' || fail "bootstrap after the seed"
import json, sqlite3, sys
W = sys.argv[1]
d = json.load(open(W + "/b1.json"))
c = sqlite3.connect(W + "/rcft.db")
key, cm = c.execute("SELECT content_key, completeness FROM character_space WHERE label = '3.16.a.33o2'").fetchone()
n = c.execute("SELECT COUNT(*) FROM character_vector v JOIN character_space s ON s.id = v.space_id WHERE s.label = '3.16.a.33o2'").fetchone()[0]
ns = sqlite3.connect(W + "/candidates.db").execute("SELECT orbits FROM cand_set WHERE population = 'candidates' AND space_key = ?", (key,)).fetchone()[0]
print("bootstrap merge:", d["added"], "refused", len(d["refused_deletions"]), "completeness", cm, "rows", n, "candidates", ns)
sys.exit(0 if not d["refused_deletions"] and not d["conflicts"] and cm == "bootstrap" and n == 7 and ns == 8 else 1)
PY

# 4. Several VOAs on one character vector. The seed passes every theory of a vector on, and the merge places each:
#    above, the holomorphic vectors of c = 16 and 24 got their VOAs by the recorded decisions, each vector with ONE
#    relation over all its VOAs and a V_1 for each. (The catalogue of the smoke test holds one spec of each theory, so
#    here every VOA has one construction; a further construction of a VOA is tested by tests/e2e/rcft-merge.sh.)
#    With an empty decisions file nothing is decided: each vector keeps its first VOA, the others are rows
#    of pending_construction (no VOA, not called the same VOA), the second run is byte-identical; --record-decisions with
#    the record then places every one of them; --accept-on-occupied --reason stores them without a record, and the check
#    then fails on every such vector until the relations exist.
PLAN=$(ls seed/seed-*.plan.json | head -1)
A="$BIN/voa-admin"
"$A" rcft same-characters --rcft rcft.db > sc.json || fail "rcft same-characters on the seeded database"
"$A" rcft counts --rcft rcft.db > counts.json || fail "rcft counts"
"$A" rcft names --rcft rcft.db > names.json || fail "rcft names on the seeded database"
"$A" rcft groups --rcft rcft.db > groups.json || fail "rcft groups on the seeded database"
mkdir -p nd acc
echo '{"kind":"same-characters","decided_by":"nobody","decided_at":"never","vectors":[]}' > nd/none.json
U2() { "$PY" "$ROOT/scripts/update-rcft-db.py" --rcft nd/rcft.db --archive nd/archive.db --mtc mtc.json --catalogue "$CAT" --charlib-cache "" \
           --no-backup "$@" 2>> merge.err; }
U2 --decisions nd/none.json --seed-plan "$PLAN" > nd/s1.json
h2=$(sha256sum < nd/rcft.db)
U2 --decisions nd/none.json --seed-plan "$PLAN" > nd/s2.json
[ "$(sha256sum < nd/rcft.db)" = "$h2" ] || fail "re-applying the seed with pending constructions changed rcft.db"
"$A" rcft same-characters --rcft nd/rcft.db > nd/sc-pending.json || fail "same-characters fails on pending constructions (they are a to-do list)"
cp nd/rcft.db nd/rcft-pending.db
# (a) on a person's word, without a record
cp nd/rcft.db nd/archive.db nd/candidates.db acc/
UA() { "$PY" "$ROOT/scripts/update-rcft-db.py" --rcft acc/rcft.db --archive acc/archive.db --mtc mtc.json --catalogue "$CAT" --charlib-cache "" \
           --no-backup "$@" 2>> merge.err; }
UA --decisions nd/none.json --seed-plan "$PLAN" --accept-on-occupied --reason "test: the holomorphic VOAs of equal dim V_1" > acc/s3.json
"$A" rcft same-characters --rcft acc/rcft.db > acc/sc-none.json && fail "same-characters passed on VOAs stored without a relation"
UA --record-decisions > acc/rec.json
"$A" rcft same-characters --rcft acc/rcft.db > acc/sc.json || fail "same-characters after the relations of the record were written"
# (b) by the record: the pending constructions are placed, the database then has the VOAs of the first one
U2 --record-decisions --dry-run > nd/rec0.json
[ "$(sha256sum < nd/rcft.db)" = "$h2" ] || fail "--record-decisions --dry-run changed rcft.db"
U2 --record-decisions > nd/rec1.json
h3=$(sha256sum < nd/rcft.db)
U2 --record-decisions > nd/rec2.json
[ "$(sha256sum < nd/rcft.db)" = "$h3" ] || fail "a second --record-decisions changed rcft.db"
"$A" rcft same-characters --rcft nd/rcft.db > nd/sc.json || fail "same-characters after --record-decisions"
"$PY" - "$W" <<'PY' || fail "several VOAs on one vector"
import json, sqlite3, sys
W = sys.argv[1]
ok = True
def want(cond, what):
    global ok
    print(("ok   " if cond else "FAIL ") + what)
    ok = ok and cond
sc, counts = json.load(open(W + "/sc.json")), json.load(open(W + "/counts.json"))
sizes = sorted(v["n_voas"] for v in sc["vectors"])
several = sum(sizes)  # the VOAs on the vectors with several
want(sc["ok"] and sc["vectors_with_several_voas"] == 17 and sc["verdicts"] == {"different": 17, "undecided": 0, "unknown": 0}
     and sizes[0] == 2 and sizes[-1] == 7 and several == 59,
     "same-characters: 17 vectors with 2 to 7 VOAs (59 VOAs), each different by a stored relation")
want(all(len(v["relations"]) == 1 and len(v["relations"][0]["voas"]) == v["n_voas"] and v["relations"][0]["reference"]
         and v["relations"][0]["evidence_kind"] == "v1" and all(x.get("v1") for x in v["voas"]) for v in sc["vectors"]),
     "every such vector has ONE relation over all its VOAs, with its reference, and a V_1 for each VOA")
c = sqlite3.connect(W + "/rcft.db")
nvec, nvoa, ncon = (counts[k] for k in ("vectors_with_a_voa", "voas", "constructions"))
# the seed: 36 vectors with 78 VOAs (17 of the vectors carry 59 VOAs between them); the bootstrap of 33/2: 6 more
# vectors with one VOA each. One construction per VOA: the catalogue holds one spec of each theory.
want((nvec, nvoa, ncon) == (42, 84, 84) and counts["voas_with_several_constructions"] == 0 and counts["relations"] == 17
     and counts["pending_constructions"] == 0 and nvoa == c.execute("SELECT COUNT(*) FROM voa").fetchone()[0]
     and nvec == c.execute("SELECT COUNT(DISTINCT vector_id) FROM realization").fetchone()[0],
     "the three counts: 42 vectors with a VOA, 84 VOAs, 84 constructions (got %d, %d, %d)" % (nvec, nvoa, ncon))
want(c.execute("SELECT COUNT(*) FROM construction WHERE how != 'defining'").fetchone()[0] == 0, "every VOA has its defining construction only")
want(c.execute("SELECT COUNT(*) FROM voa v WHERE (SELECT COUNT(DISTINCT r.vector_id) FROM construction k JOIN realization r ON r.construction_id = k.id "
               "WHERE k.voa_id = v.id) != 1").fetchone()[0] == 0, "every VOA has exactly one character vector")
s1, s2 = (json.load(open(W + f"/nd/s{i}.json")) for i in (1, 2))
nv = lambda f: sqlite3.connect(W + f).execute("SELECT COUNT(*) FROM voa").fetchone()[0]
npend = lambda f: sqlite3.connect(W + f).execute("SELECT COUNT(*) FROM pending_construction").fetchone()[0]
pend = s1["occupied_vectors"]["pending"]
seed_voas = s1["added"]["voas"] + len(pend)  # the VOAs of the seed: those stored at once and those the record places later
want(len(pend) == 42 and npend("/nd/rcft-pending.db") == 42 and s1["added"]["pending"] == 42 and not s1["occupied_vectors"]["different"]
     and nv("/nd/rcft-pending.db") == s1["added"]["voas"],
     "no decision: 42 constructions pending (1 at c = 16, 41 at c = 24), rows of pending_construction, no VOA (got %d pending, %d VOAs)"
     % (len(pend), nv("/nd/rcft-pending.db")))
p16 = [e for e in pend if e["vector"].startswith("1.1.a.16.")]
want(len(p16) == 1 and p16[0]["new"]["name"] == "V_D16+" and p16[0]["new"]["v1"] == "D16,1" and p16[0]["stored"][0]["name"] == "V_E8^2"
     and p16[0]["stored"][0]["v1"] == "E8,1^2" and p16[0]["not_recorded_against"][0]["status"] == "undecided",
     "the pending entry has what a person needs: the vector, the stored VOA, the new construction, V_1 of both")
want(len(s2["occupied_vectors"]["pending"]) == 42 and s2["added"]["voas"] == 0 and "pending" not in s2["added"],
     "the second run: the same 42 pending, nothing written")
scp = json.load(open(W + "/nd/sc-pending.json"))
want(scp["ok"] and scp["pending_constructions"] == 42 and scp["counts"]["vectors_with_a_pending_construction"] == 17,
     "the check passes with pending constructions and counts them (42 on 17 vectors)")
s3, none, accrec, acc = (json.load(open(W + "/acc/" + f)) for f in ("s3.json", "sc-none.json", "rec.json", "sc.json"))
want(s3["added"]["voas"] == 42 and len(s3["occupied_vectors"]["accepted"]) == 42 and not s3["occupied_vectors"]["pending"] and nv("/acc/rcft.db") == seed_voas
     and npend("/acc/rcft.db") == 0 and s3["same_characters"]["ok"] is False and len(s3["same_characters"]["undecided"]) == 17,
     "--accept-on-occupied: 42 stored by the given reason; the merge's own check says 17 vectors are undecided")
want(none["verdicts"]["undecided"] == 17 and not none["ok"] and accrec["added"]["relations"] == 17 and acc["verdicts"]["different"] == 17 and acc["ok"],
     "same-characters fails without relations; --record-decisions writes the 17 relations of the record; then it passes")
r0, r1, r2, scn = (json.load(open(W + "/nd/" + f)) for f in ("rec0.json", "rec1.json", "rec2.json", "sc.json"))
want(len(r0["placed"]) == 42 and len(r1["placed"]) == 42 and all(p["as"] == "new" for p in r1["placed"]) and r1["pending"] == {"before": 42, "after": 0}
     and not r2["placed"] and nv("/nd/rcft.db") == seed_voas and scn["ok"] and scn["verdicts"]["different"] == 17,
     "--record-decisions: the dry run lists the 42, the run places them as new VOAs with their relations, a second run places nothing")
# the seeded database of step 1 holds the same VOAs as the seed placed by the record, plus those of the bootstrap of 33/2
b1 = json.load(open(W + "/b1.json"))
want(nvoa == seed_voas + b1["added"]["voas"], "step 1 + the bootstrap = the seed (%d VOAs) + the bootstrap's new VOAs (%d)" % (seed_voas, b1["added"]["voas"]))
sys.exit(0 if ok else 1)
PY
# 5. A construction that a recorded decision calls one VOA with a stored one: a further construction of that VOA with
#    how = 'decision' and the reason. (The record used here, V_D16+ = V_E8^2, is FALSE mathematics: it tests the
#    bookkeeping only, on a scratch copy.)
mkdir -p same
cp nd/rcft-pending.db same/rcft.db
cp nd/candidates.db same/candidates.db
"$PY" - "$W" "$PLAN" <<'PY'
import json, sqlite3, sys
W = sys.argv[1]
c = sqlite3.connect(W + "/same/rcft.db")
lab, key, vl, vk = c.execute("SELECT o.label, k.content_key, v.label, v.content_key FROM voa o JOIN construction k ON k.voa_id = o.id "
                             "JOIN realization r ON r.construction_id = k.id JOIN character_vector v ON v.id = r.vector_id WHERE k.name = 'V_E8^2'").fetchone()
d16 = next(x for r in json.load(open(sys.argv[2]))["results"] for v in r["vectors"] for x in v["voas"] if x["name"] == "V_D16+")
json.dump({"kind": "same-characters", "decided_by": "test", "decided_at": "2000-01-30", "vectors": [{"vector": vl, "vector_key": vk, "relations": [], "voas": [
    {"id": lab, "rows": [{"label": lab, "key": key}, {"label": "(new)", "key": d16["content_key"]}],
     "same": {"how": "decision", "reference": "a test of the bookkeeping only: false mathematics"}}]}]}, open(W + "/same/decisions.json", "w"))
PY
U3() { "$PY" "$ROOT/scripts/update-rcft-db.py" --rcft same/rcft.db --archive same/archive.db --mtc mtc.json --catalogue "$CAT" --charlib-cache "" \
           --no-backup --decisions same/decisions.json "$@" 2>> merge.err; }
U3 --seed-plan "$PLAN" > same/s1.json
h4=$(sha256sum < same/rcft.db)
U3 --seed-plan "$PLAN" > same/s2.json
[ "$(sha256sum < same/rcft.db)" = "$h4" ] || fail "the second merge with the decision changed rcft.db"
"$PY" - "$W" <<'PY' || fail "the same VOA by a recorded decision"
import json, sqlite3, sys
W = sys.argv[1]
s1, s2 = (json.load(open(W + f"/same/s{i}.json")) for i in (1, 2))
c = sqlite3.connect(W + "/same/rcft.db")
row = c.execute("SELECT v.label, k.how, k.reason FROM construction k JOIN voa v ON v.id = k.voa_id WHERE k.name = 'V_D16+'").fetchone()
nv, npend = c.execute("SELECT COUNT(*) FROM voa").fetchone()[0], c.execute("SELECT COUNT(*) FROM pending_construction").fetchone()[0]
before = sqlite3.connect(W + "/nd/rcft-pending.db").execute("SELECT COUNT(*) FROM voa").fetchone()[0]
o = s1["occupied_vectors"]
ok = (len(o["same"]) == 1 and o["same"][0]["new"]["name"] == "V_D16+" and o["same"][0]["how"] == "decision" and len(o["pending"]) == 41
      and s1["added"]["voas"] == 0 and s1["added"]["constructions"] == 1 and s2["added"].get("constructions", 0) == 0
      and row[1] == "decision" and row[2].startswith("a test") and nv == before and npend == 41
      and c.execute("SELECT COUNT(*) FROM construction WHERE voa_id = (SELECT voa_id FROM construction WHERE name = 'V_D16+')").fetchone()[0] == 2)
print("same by a recorded decision: a further construction of", row[0], "with how =", row[1], "and its reason; the other", npend, "still pending:", ok)
sys.exit(0 if ok else 1)
PY
echo PASS
