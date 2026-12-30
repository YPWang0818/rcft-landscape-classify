#!/usr/bin/env bash
# The merge (scripts/update-rcft-db.py) on the snapshot of a smoke-test work directory (tests/e2e/smoke.sh; B03-00019@33/2
# there has 11 RH vectors: 3 excluded, 8 consistent, 7 identified), into fresh databases under WORK/merge-test:
#   1. --skip-target leaves a target out; then the full merge: the space of 33/2 with 8 candidates, 7 identified rows;
#   2. again: rcft.db and candidates.db byte-identical; --check-jobs 3 gives the same plan; --reuse-plan takes it;
#   3. a dry run writes nothing;
#   4. a second snapshot that disagrees on one vector: a conflict, nothing merged;
#   5. that snapshot alone: the vanished vector is a refused deletion; with --allow-delete it leaves the candidate set,
#      and the first snapshot brings it back;
#   6. an incomplete result is blocked;
#   7. counted spaces: the result's vectors parked and the snapshot made without them (scripts/snapshot-db.py
#      --without-parked): the space is `counted` (11 candidates, pending), no vector; again byte-identical; the
#      analysed result then makes it `bootstrap`; parked vectors in a full snapshot are blocked;
#   8. the names of the merged VOAs pass `voa-admin rcft names`.
#   tests/e2e/rcft-merge.sh WORK     env: BIN (default build/release/bin), PYTHON (python3)
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
SRC=$(cd "${1:?usage: rcft-merge.sh WORK (a tests/e2e/smoke.sh work directory)}" && pwd)
BIN=$(cd "${BIN:-$ROOT/build/release/bin}" && pwd)
PY=${PYTHON:-python3}
export PATH=$BIN:$PATH VOA_ADMIN=$BIN/voa-admin
T=B03-00019@33/2
A=$(ls "$SRC"/db/snapshots/*.db | head -1)
W=$SRC/merge-test
rm -rf "$W"
mkdir -p "$W/snap" "$W/counted" "$W/counted-full"
cd "$W"
fail() { echo "FAIL: $*"; exit 1; }
q() { "$PY" -c "import sqlite3, sys; print(sqlite3.connect(sys.argv[1]).execute(sys.argv[2]).fetchone()[0])" "$@"; }
mut() { cp "$A" "$2"; "$PY" -c "import sqlite3, sys; c = sqlite3.connect(sys.argv[1]); c.executescript(sys.argv[2]); c.commit()" "$2" "$1"; }
h() { sha256sum "$1/rcft.db" "$1/candidates.db" | cut -d' ' -f1 | tr '\n' ' '; }
# the other targets of the snapshot are skipped throughout: the tests look at one space
OTHERS=$("$PY" -c "import sqlite3, sys; print(' '.join(a + '@' + c for a, c in sqlite3.connect(sys.argv[1]).execute('SELECT m.atlas_id, t.c FROM target t JOIN mtc m ON m.id = t.mtc_id') if a + '@' + c != sys.argv[2]))" "$A" "$T")
U() { local d=$1; shift; "$PY" "$ROOT/scripts/update-rcft-db.py" --rcft "$d/rcft.db" --archive "$d/archive.db" --mtc "$SRC/db/mtc.json" \
        --catalogue "$SRC/db/catalogue/current.db" --charlib-cache "" --skip-target $OTHERS "$@" 2>> "$W/merge.log"; }
cp "$A" snap/a.db
RID=$(q snap/a.db "SELECT r.id FROM result r JOIN target t ON t.id = r.target_id JOIN mtc m ON m.id = t.mtc_id WHERE m.atlas_id || '@' || t.c = '$T'")
NV=$(q snap/a.db "SELECT COUNT(*) FROM vector WHERE result_id = $RID")

# 1. skip, then merge
U "$W" --snapshot snap/a.db --skip-target "$T" > r0.json
"$PY" -c "import json, sys; d = json.load(open(sys.argv[1])); print('skip-target:', len(d['skipped']), 'skipped,', len(d['merged']), 'merged'); sys.exit(0 if len(d['skipped']) == 8 and not d['merged'] else 1)" r0.json || fail "skip-target"
U "$W" --snapshot snap/a.db > r1.json
"$PY" - r1.json <<'PY' || fail "first merge"
import json, sys
d = json.load(open(sys.argv[1]))
want = {"spaces": 1, "vectors": 7, "voas": 7, "realizations": 7, "excluded": 3, "certificates": 1, "candidates": 8}
print("merge 1:", d["added"])
sys.exit(0 if d["added"] == want and len(d["merged"]) == 1 else 1)
PY
LABEL=$(q rcft.db "SELECT label FROM character_space")

# 2. idempotent; the check in 3 processes gives the same plan; --reuse-plan
H1=$(h "$W")
U "$W" --snapshot snap/a.db > r2.json
[ "$(h "$W")" = "$H1" ] || fail "the second merge changed rcft.db or candidates.db"
cp snap/a.plan.json plan1.json
U "$W" --snapshot snap/a.db --check-jobs 3 > /dev/null
"$PY" -c "import json, sys; a, b = (json.load(open(f)) for f in sys.argv[1:]); [x.pop('plan_key', None) for x in (a, b)]; sys.exit(0 if a == b else 1)" plan1.json snap/a.plan.json ||
    fail "the plan of 3 processes differs"
U "$W" --snapshot snap/a.db --reuse-plan > /dev/null
grep -q "^plan reused" merge.log || fail "the plan was not reused"
[ "$(h "$W")" = "$H1" ] || fail "the merges with --check-jobs / --reuse-plan changed rcft.db"
echo "merge 2: byte-identical; --check-jobs 3: the same plan; --reuse-plan: reused"

# 3. a dry run writes nothing
mut "UPDATE vector SET verdict = 'excluded', flags = '[\"excl:excluded:second-moment\"]', excl_output = '{\"test\":\"second-moment\",\"reason\":\"test\",\"certificate\":null}' WHERE result_id = $RID AND a = '[0,2]'" snap/b.db
[ "$(q snap/b.db "SELECT COUNT(*) FROM vector WHERE verdict = 'excluded' AND a = '[0,2]'")" = 1 ] || fail "the mutation did not apply"
U "$W" --snapshot snap/b.db --dry-run --allow-delete > /dev/null
[ "$(h "$W")" = "$H1" ] || fail "a dry run changed rcft.db"
echo "dry run: nothing written"

# 4. two snapshots that disagree: a conflict
U "$W" --snapshot snap/a.db snap/b.db > r3.json
"$PY" -c "import json, sys; d = json.load(open(sys.argv[1])); print('two snapshots:', len(d['conflicts']), 'conflict'); sys.exit(0 if len(d['conflicts']) == 1 and not d['merged'] else 1)" r3.json || fail "conflict"

# 5. deletion refused, allowed, and the vector back
U "$W" --snapshot snap/b.db > r4.json
"$PY" -c "import json, sys; d = json.load(open(sys.argv[1])); print('deletion refused:', len(d['refused_deletions'])); sys.exit(0 if len(d['refused_deletions']) == 1 else 1)" r4.json || fail "refused deletion"
U "$W" --snapshot snap/b.db --allow-delete > /dev/null
[ "$(q candidates.db "SELECT orbits FROM cand_set WHERE population = 'candidates'")" = 7 ] || fail "allow-delete (the candidate set)"
U "$W" --snapshot snap/a.db > /dev/null
[ "$(q candidates.db "SELECT orbits FROM cand_set WHERE population = 'candidates'")" = 8 ] || fail "the vector [0,2] did not come back"
[ "$(q rcft.db "SELECT COUNT(*) FROM character_vector")" = 7 ] || fail "identified rows"
echo "allow-delete: [0,2] left the candidate set and came back"

# 6. incomplete: blocked
mut "UPDATE result SET complete = 0" snap/c.db
U "$W" --snapshot snap/c.db > r5.json
"$PY" -c "import json, sys; d = json.load(open(sys.argv[1])); w = [b['why'] for b in d['blocked']]; print('incomplete:', w); sys.exit(0 if w == [['incomplete']] else 1)" r5.json || fail "blocked"

# 7. counted spaces
cp "$SRC/db/bootstrap_data.db" counted/bd.db
"$PY" -c "import sqlite3, sys; c = sqlite3.connect(sys.argv[1]); c.execute(\"UPDATE vector SET mlde_status = 'parked' WHERE result_id = ?\", (int(sys.argv[2]),)); c.commit()" counted/bd.db "$RID"
"$PY" "$ROOT/scripts/snapshot-db.py" counted/bd.db snap/e.db --without-parked > counted/snapshot.json
U "$W/counted" --snapshot snap/e.db --no-backup > r7.json
"$PY" - r7.json counted/rcft.db "$NV" <<'PY' || fail "counted merge"
import json, sqlite3, sys
d = json.load(open(sys.argv[1]))
rc = sqlite3.connect(sys.argv[2])
sp = rc.execute("SELECT completeness, candidate_count, candidate_state FROM character_space").fetchall()
nv = rc.execute("SELECT COUNT(*) FROM character_vector").fetchone()[0]
print("counted:", sp, nv, "vectors; report", d["counted"])
sys.exit(0 if sp == [("counted", int(sys.argv[3]), "pending")] and nv == 0 and d["added"]["vectors"] == 0 else 1)
PY
H7=$(h "$W/counted")
U "$W/counted" --snapshot snap/e.db --no-backup > /dev/null
[ "$(h "$W/counted")" = "$H7" ] || fail "the second counted merge changed rcft.db"
U "$W/counted" --snapshot snap/a.db --no-backup > /dev/null
[ "$(q counted/rcft.db "SELECT completeness || ' ' || candidate_count || ' ' || (SELECT COUNT(*) FROM character_vector) FROM character_space")" = "bootstrap 8 7" ] ||
    fail "the analysed result did not make the counted space bootstrap"
"$PY" "$ROOT/scripts/snapshot-db.py" counted/bd.db snap/g.db > /dev/null   # parked vectors in a full snapshot
U "$W/counted-full" --snapshot snap/g.db --no-backup > r9.json
"$PY" -c "import json, sys; d = json.load(open(sys.argv[1])); w = [x for b in d['blocked'] for x in b['why']]; print('parked in a full snapshot:', w); sys.exit(0 if any('parked' in x for x in w) and not d['merged'] else 1)" r9.json ||
    fail "parked vectors in a full snapshot were not blocked"
echo "counted: $NV candidates, no vector; again byte-identical; then bootstrap (8 candidates, 7 identified)"

# 8. names
"$BIN/voa-admin" rcft names --rcft rcft.db > names.json || fail "voa-admin rcft names"
echo "names: $("$PY" -c "import json, sys; r = json.load(open(sys.argv[1])); print(r['named'], 'named,', len(r['described']), 'described')" names.json); space $LABEL"
echo PASS
