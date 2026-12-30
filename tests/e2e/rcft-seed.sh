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
#      consistent vectors (no refused deletion), and the space becomes `bootstrap`.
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
nvoa = lambda l: c.execute("SELECT COUNT(*) FROM voa_realization r JOIN character_vector v ON v.id = r.vector_id JOIN character_space s "
                           "ON s.id = v.space_id WHERE s.label = ?", (l,)).fetchone()[0]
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
echo PASS
