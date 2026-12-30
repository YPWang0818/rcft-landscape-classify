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
#   8. the names of the merged VOAs pass `voa-admin rcft names`; --rename-voas puts a wrong name right (a dry run changes
#      nothing);
#   9. one VOA, any number of constructions (rcft.db schema 8): a VOA stored as two VOAs (a second spec of its
#      construction) fails `rcft names` and `rcft same-characters`; `rcft twice` proves the set; --merge-stored-twice
#      makes them one VOA with two constructions (the second label retired with replaced_by, nothing lost); a dry run
#      and a second run change nothing; merging the snapshot again and a snapshot that identifies the vector with the
#      second spec change nothing; one with a third spec adds a third construction of the VOA, never a VOA;
#  10. several VOAs on one vector: the identification lists groups of constructions (M(4,3) x V_D16+ beside
#      M(4,3) x V_E8^2 on [1,1]); a construction with the characters of a VOA of its vector is a row of
#      pending_construction (no VOA; a second merge changes nothing) unless a decision is recorded;
#      --accept-on-occupied stores it as a VOA and `rcft same-characters` then fails until --record-decisions writes the
#      relation of a record (the unedited template of the check decides nothing); a construction that is a VOA of the
#      vector by a proven identity becomes a further construction of it with how = 'identity'; the three counts.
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
want = {"spaces": 1, "vectors": 7, "voas": 7, "constructions": 7, "realizations": 7, "excluded": 3, "certificates": 1, "candidates": 8}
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

# 8. names: every construction named by the naming function; --rename-voas puts a wrong name right
"$BIN/voa-admin" rcft names --rcft rcft.db > names.json || fail "voa-admin rcft names"
echo "names: $("$PY" -c "import json, sys; r = json.load(open(sys.argv[1])); print(r['named'], 'named,', len(r['described']), 'described')" names.json); space $LABEL"
mkdir -p names3
cp rcft.db archive.db candidates.db names3/
"$PY" -c "import sqlite3, sys; c = sqlite3.connect(sys.argv[1]); c.execute('UPDATE construction SET name = ? WHERE id = (SELECT min(id) FROM construction)', ('wrong',)); c.commit()" names3/rcft.db
hn=$(sha256sum < names3/rcft.db)
U "$W/names3" --rename-voas --dry-run > rn0.json
[ "$(sha256sum < names3/rcft.db)" = "$hn" ] || fail "--rename-voas --dry-run changed rcft.db"
U "$W/names3" --rename-voas --no-backup > rn1.json
"$PY" -c "import json, sys; d = json.load(open(sys.argv[1])); print('rename-voas:', d['renamed']); sys.exit(0 if d['n_renamed'] == 1 and d['renamed'][0]['from'] == 'wrong' else 1)" rn1.json ||
    fail "--rename-voas"
"$BIN/voa-admin" rcft names --rcft names3/rcft.db > /dev/null || fail "the names after --rename-voas fail the checks"
echo "rename-voas: a wrong name put right; the dry run changes nothing"

# 9. one VOA, any number of constructions. The VOA B16,1 is stored a second time, as a second VOA, under the c8 recipe
# of its block: two VOAs on one vector that are one VOA by construction.
mkdir -p twice
cp rcft.db archive.db candidates.db twice/   # the three files go together
UT() { U "$W/twice" --no-backup "$@"; }
DUP='{"charlib":1,"kind":"c8","recipe":{"generators":[],"blocks":["B16,1"],"kind":"sce"}}'
"$PY" - twice/rcft.db "$DUP" > twice/labels <<'PY' || fail "a VOA stored twice (setup)"
import hashlib, json, os, sqlite3, subprocess, sys
c = sqlite3.connect(sys.argv[1])
dup = json.loads(sys.argv[2])
cid, vid, label, spec, cc = c.execute("SELECT k.id, v.id, v.label, k.spec, v.c FROM voa v JOIN construction k ON k.id = v.primary_construction "
                                     "WHERE k.name = 'B16,1'").fetchone()
vec, rm = c.execute("SELECT vector_id, row_map FROM realization WHERE construction_id = ?", (cid,)).fetchone()
build = lambda s: json.loads(subprocess.run([os.environ["VOA_ADMIN"], "charlib", "build", "--depth", "12", json.dumps(s)],
                                            capture_output=True, text=True, check=True).stdout)["modules"]
orig, new, rm = build(json.loads(spec)), build(dup), json.loads(rm)
char = lambda m: (m["h"], m["coeffs"])
new_rm = [rm[[char(o) for o in orig].index(char(m))] for m in new]  # the characters are distinct: one module each
text = json.dumps(dup, separators=(",", ":"), sort_keys=True)
n = max(int(l.rsplit(".", 1)[1]) for (l,) in c.execute("SELECT label FROM voa WHERE c = ?", (cc,))) + 1
dl = label.rsplit(".", 1)[0] + f".{n}"
v2 = c.execute("INSERT INTO voa (label, c, primary_construction) VALUES (?, ?, 0)", (dl, cc)).lastrowid
k2 = c.execute("INSERT INTO construction (content_key, spec, name, name_tex, family, voa_id, how) "
               "SELECT ?, ?, name, name_tex, family, ?, 'defining' FROM construction WHERE id = ?",
               (hashlib.sha256(text.encode()).hexdigest(), text, v2, cid)).lastrowid
c.execute("UPDATE voa SET primary_construction = ? WHERE id = ?", (k2, v2))
c.execute("INSERT INTO realization (construction_id, vector_id, row_map) VALUES (?, ?, ?)", (k2, vec, json.dumps(new_rm, separators=(",", ":"))))
c.commit()
print(label, dl)
PY
read KEEP DUPL < twice/labels
if "$BIN/voa-admin" rcft names --rcft twice/rcft.db > tw-names0.json; then fail "rcft names passed with a VOA stored twice"; fi
"$PY" -c "import json, sys; r = json.load(open(sys.argv[1])); t = r['failures']['stored_twice']; print('stored twice:', t); sys.exit(0 if not r['ok'] and len(t) == 1 and t[0]['same_construction'] and sorted(t[0]['voas']) == sorted(sys.argv[2:]) else 1)" tw-names0.json "$KEEP" "$DUPL" ||
    fail "rcft names does not report the VOA stored twice"
if "$BIN/voa-admin" rcft same-characters --rcft twice/rcft.db > tw-sc0.json; then fail "rcft same-characters passed with a VOA stored as two"; fi
"$PY" -c "import json, sys; p = json.load(open(sys.argv[1]))['problems']; print('same-characters:', [x['problem'] for x in p]); sys.exit(0 if len(p) == 1 and 'merge' in p[0]['problem'] and sorted(p[0]['voas']) == sorted(sys.argv[2:]) else 1)" tw-sc0.json "$KEEP" "$DUPL" ||
    fail "rcft same-characters does not say to merge the two VOAs"
"$BIN/voa-admin" rcft twice --rcft twice/rcft.db > tw-plan.json
"$PY" -c "import json, sys; d = json.load(open(sys.argv[1])); s = d['sets']; print('twice:', [(x['keep']['label'], [(r['label'], r['how']['how']) for r in x['merge']], x['characters']) for x in s]); sys.exit(0 if len(s) == 1 and s[0]['mergeable'] and s[0]['keep']['label'] == sys.argv[2] and [(r['label'], r['how']['how']) for r in s[0]['merge']] == [(sys.argv[3], 'construction')] and s[0]['characters']['ok'] else 1)" tw-plan.json "$KEEP" "$DUPL" ||
    fail "rcft twice"
ht=$(sha256sum < twice/rcft.db)
UT --merge-stored-twice --dry-run > /dev/null
[ "$(sha256sum < twice/rcft.db)" = "$ht" ] || fail "--merge-stored-twice --dry-run changed rcft.db"
UT --merge-stored-twice > tw1.json
"$PY" - tw1.json twice/rcft.db "$KEEP" "$DUPL" "$DUP" <<'PY' || fail "--merge-stored-twice"
import hashlib, json, sqlite3, sys
d = json.load(open(sys.argv[1]))
c = sqlite3.connect(sys.argv[2])
keep, dup, spec = sys.argv[3], sys.argv[4], sys.argv[5]
rows = c.execute("SELECT label, kind, replaced_by, content_key FROM retired_label WHERE kind = 'voa'").fetchall()
vec = c.execute("SELECT COUNT(*) FROM retired_range").fetchone()[0]  # the vector deleted in step 5 was open: no label
key = hashlib.sha256(json.dumps(json.loads(spec), separators=(",", ":"), sort_keys=True).encode()).hexdigest()
nv = c.execute("SELECT COUNT(*) FROM voa").fetchone()[0]
gone = c.execute("SELECT COUNT(*) FROM voa WHERE label = ?", (dup,)).fetchone()[0]
# nothing is lost: the second spec is a construction of the VOA that stays, with how it is known to be that VOA
cons = c.execute("SELECT k.how, k.content_key FROM construction k JOIN voa v ON v.id = k.voa_id WHERE v.label = ? ORDER BY k.id", (keep,)).fetchall()
print("merge-stored-twice:", d["retired"], "; retired VOA labels", rows, "; retired vector labels", vec, "; VOAs", nv, "; constructions of", keep, [h for h, _ in cons],
      "; integrity", d["integrity_check"])
# the report of the merged VOA: how it is known (the link between the two constructions that say so), what each
# construction said before and says now, and the VOA row that went, in full
(r,) = d["retired"]
said = [(x["said"]["how"], x["says"]["how"], x["says"]["same_as"] != x["construction"]) for x in r["restated"]]
retired_ok = ({k: r[k] for k in ("label", "replaced_by", "how", "constructions_moved")} == {"label": dup, "replaced_by": keep, "how": "construction", "constructions_moved": 1}
              and r["from"] == r["with"] == "B16,1" and said == [("defining", "construction", True)]
              and r["voa_row_removed"] == {"label": dup, "reference": None, "primary_construction": key})
sys.exit(0 if retired_ok and rows == [(dup, "voa", keep, key)]
         and nv == 7 and not gone and vec == 0 and [h for h, _ in cons] == ["defining", "construction"] and cons[1][1] == key
         and c.execute("SELECT COUNT(*) FROM construction").fetchone()[0] == 8 and c.execute("SELECT COUNT(*) FROM realization").fetchone()[0] == 8
         and d["integrity_check"] == "ok" and d["schema_version"] == "8" and not d["not_merged"] and d["same_characters"]["ok"] else 1)
PY
"$BIN/voa-admin" rcft names --rcft twice/rcft.db > tw-names1.json || fail "rcft names fails after the merge of the VOA stored twice"
h1t=$(sha256sum < twice/rcft.db)
UT --merge-stored-twice > /dev/null
[ "$(sha256sum < twice/rcft.db)" = "$h1t" ] || fail "a second --merge-stored-twice changed rcft.db"
cp "$A" twice/s1.db
UT --snapshot twice/s1.db > tw2.json
[ "$(sha256sum < twice/rcft.db)" = "$h1t" ] || fail "merging the snapshot again changed rcft.db"
# the vector identified with the second spec (a stored construction: nothing changes), then with a third spec of the
# same construction (a third construction of the VOA, never a VOA; again: nothing changes)
n=1
for SPEC in "$DUP" '{"charlib":1,"factors":[{"charlib":1,"g":"B16","k":1,"kind":"affine"}],"kind":"product"}'; do
    n=$((n + 1))
    S=twice/s$n.db
    cp "$A" "$S"
    "$PY" - "$S" "$SPEC" <<'PY' || fail "the identification with another spec (setup)"
import json, sqlite3, sys
c = sqlite3.connect(sys.argv[1])
n = 0
for vid, io in c.execute("SELECT id, ident_output FROM vector WHERE ident_output IS NOT NULL").fetchall():
    o = json.loads(io)
    k = o.get("construction") or {}
    if (k.get("spec") or {}).get("kind") == "affine" and k["spec"].get("g") == "B16":
        k["spec"] = json.loads(sys.argv[2])
        c.execute("UPDATE vector SET ident_output = ? WHERE id = ?", (json.dumps(o), vid))
        n += 1
c.commit()
sys.exit(0 if n == 1 else 1)
PY
    UT --snapshot "$S" > tw3.json
    "$PY" - tw3.json "$n" "$KEEP" <<'PY' || fail "a spec of a stored VOA was stored as a VOA again ($SPEC)"
import json, sys
d = json.load(open(sys.argv[1]))
third = sys.argv[2] == "3"
more = d.get("further_constructions", [])
print("another spec of B16,1:", d["added"], "blocked", len(d["blocked"]), "further constructions", [(x["voa"], x["how"]) for x in more])
ok = d["added"]["voas"] == 0 and not d["blocked"] and d["same_characters"]["ok"]
ok = ok and (more == [] if not third else [(x["voa"], x["how"]) for x in more] == [(sys.argv[3], "construction")] and d["added"]["constructions"] == 1)
sys.exit(0 if ok else 1)
PY
    if [ "$n" = 2 ]; then
        [ "$(sha256sum < twice/rcft.db)" = "$h1t" ] || fail "an identification with a stored construction of a VOA changed rcft.db ($SPEC)"
    else
        h1t=$(sha256sum < twice/rcft.db)
        UT --snapshot "$S" > /dev/null
        [ "$(sha256sum < twice/rcft.db)" = "$h1t" ] || fail "merging the third spec again changed rcft.db"
        [ "$(q twice/rcft.db "SELECT COUNT(*) FROM construction k JOIN voa v ON v.id = k.voa_id WHERE v.label = '$KEEP'")" = 3 ] || fail "B16,1 does not have three constructions"
    fi
done
"$BIN/voa-admin" rcft names --rcft twice/rcft.db > /dev/null || fail "rcft names with a VOA of three constructions"
echo "stored as two VOAs: reported by rcft names and same-characters, proved by rcft twice, merged into one VOA with its constructions; a further spec is a further construction"

# 10. several VOAs on one vector. The vector [1,1] is M(4,3) x V_E8^2 in rcft.db; M(4,3) x V_D16+ has the same characters
# and is another VOA.
#   - the identification lists both, as two groups (the merge stores the first and reports the others);
#   - a snapshot whose identification names M(4,3) x V_D16+: the construction is PENDING (a row of
#     pending_construction, no VOA); a second time nothing changes (rcft.db byte-identical);
#   - --accept-on-occupied --reason stores it as a VOA (the pending row goes); `rcft same-characters` then fails on the
#     vector (undecided); the unedited template of the check decides nothing; --record-decisions with a file that
#     records the two as different writes the relation, and the check passes;
#   - a snapshot that names M(4,3) x Ex(D16,1; Z2) after that: the VOA M(4,3) x V_D16+ by the proven identity
#     lattice-d16-plus: a further construction of it with how = 'identity', and the report says by which identity.
"$PY" - "$A" <<'PY' || fail "the identification's groups in the snapshot"
import json, sqlite3, sys
c = sqlite3.connect(sys.argv[1])
o = next(o for o in (json.loads(x) for (x,) in c.execute("SELECT ident_output FROM vector WHERE ident_output IS NOT NULL"))
         if (o.get("construction") or {}).get("name") == "M(4,3) x V_E8^2")
names = [g["name"] for g in o["groups"]]
print("groups of [1,1]:", o["n_groups"], "groups,", o["n_matches"], "matches, listed", o["listed"]["groups"], "truncated", o["truncated"], "; first two:", names[:2])
ok = names[:2] == ["M(4,3) x V_E8^2", "M(4,3) x V_D16+"] and o["other_groups"] == o["n_groups"] - 1 and o["truncated"] == (o["n_groups"] > len(names))
ok = ok and o["groups"][0].get("chosen") and all(g["rebuilt"] for g in o["groups"][:2])
sys.exit(0 if ok else 1)
PY
"$PY" - r1.json <<'PY' || fail "the first merge's report of the other groups"
import json, sys
d = json.load(open(sys.argv[1]))
og = d["other_groups"]
full = json.load(open(og["full_list"]))
twin = [v for v in full["vectors"] if v["voa"] == "M(4,3) x V_E8^2"]
print("other groups:", og["vectors"], "vectors,", og["other_groups"], "groups; file", og["full_list"])
sys.exit(0 if len(twin) == 1 and "M(4,3) x V_D16+" in [g.get("name") for g in twin[0]["other"]] and og["vectors"] == len(full["vectors"]) else 1)
PY
n=3
for CASE in pending pending-again accept; do
    n=$((n + 1))
    S=twice/s$n.db
    cp "$A" "$S"
    "$PY" - "$S" <<'PY' || fail "the identification with V_D16+ (setup)"
import json, sqlite3, sys
c = sqlite3.connect(sys.argv[1])
n = 0
for vid, io in c.execute("SELECT id, ident_output FROM vector WHERE ident_output IS NOT NULL").fetchall():
    o = json.loads(io)
    k = o.get("construction") or {}
    if k.get("name") == "M(4,3) x V_E8^2":
        f = k["spec"]["factors"]
        assert f[1] == {"V1": "E8,1^2", "c": 16, "kind": "holomorphic"}, f
        k["spec"] = dict(k["spec"], factors=[f[0], {"V1": "D16,1", "c": 16, "kind": "holomorphic"}])
        k["name"] = "M(4,3) x V_D16+"
        c.execute("UPDATE vector SET ident_output = ? WHERE id = ?", (json.dumps(o), vid))
        n += 1
c.commit()
sys.exit(0 if n == 1 else 1)
PY
    if [ "$CASE" = accept ]; then
        UT --snapshot "$S" --accept-on-occupied --reason "test: V_1 contains D16, not E8 + E8" > "tw-occ-$CASE.json"
    else
        UT --snapshot "$S" > "tw-occ-$CASE.json"
        [ "$(q twice/rcft.db "SELECT COUNT(*) FROM voa")" = 7 ] || fail "a construction on an occupied vector became a VOA without a decision ($CASE)"
        [ "$(q twice/rcft.db "SELECT COUNT(*) || ':' || MIN(name) FROM pending_construction")" = "1:M(4,3) x V_D16+" ] || fail "the pending construction is not in pending_construction ($CASE)"
        if [ "$CASE" = pending ]; then hpt=$(sha256sum < twice/rcft.db); else
            [ "$(sha256sum < twice/rcft.db)" = "$hpt" ] || fail "the same pending construction a second time changed rcft.db"
        fi
    fi
done
"$BIN/voa-admin" rcft same-characters --rcft twice/rcft.db --template 1 > tw-sc-undecided.json && fail "same-characters passed on an undecided vector"
"$PY" - "$W" <<'PY' || fail "several VOAs on one vector (pending, accepted, the check)"
import json, sqlite3, sys
W = sys.argv[1]
p, p2, a = (json.load(open(W + f"/tw-occ-{k}.json")) for k in ("pending", "pending-again", "accept"))
c = sqlite3.connect(W + "/twice/rcft.db")
ok = True
def want(cond, what):
    global ok
    print(("ok   " if cond else "FAIL ") + what)
    ok = ok and cond
for name, d in (("first", p), ("again", p2)):
    e = d["occupied_vectors"]["pending"]
    want(len(e) == 1 and e[0]["new"]["name"] == "M(4,3) x V_D16+" and [s["name"] for s in e[0]["stored"]] == ["M(4,3) x V_E8^2"]
         and d["added"]["voas"] == 0 and d["added"].get("pending", 0) == (1 if name == "first" else 0) and not d["blocked"] and not d["conflicts"]
         and d["same_characters"]["ok"] and d["same_characters"]["pending_constructions"] == 1,
         f"pending ({name}): listed with the stored VOA, a row of pending_construction once, no VOA, nothing blocked, the check passes")
e = a["occupied_vectors"]["accepted"]
on = [n for (n,) in c.execute("SELECT o.name FROM voa_shown o JOIN voa_vector x ON x.voa_id = o.id JOIN character_vector v ON v.id = x.vector_id "
                             "WHERE v.a = '[1,1]' ORDER BY o.id")]
want(len(e) == 1 and a["added"]["voas"] == 1 and on == ["M(4,3) x V_E8^2", "M(4,3) x V_D16+"] and a["same_characters"]["ok"] is False
     and len(a["same_characters"]["undecided"]) == 1 and c.execute("SELECT COUNT(*) FROM pending_construction").fetchone()[0] == 0,
     "--accept-on-occupied: stored on a person's reason, no longer pending; the merge's check says 1 vector undecided")
sc = json.load(open(W + "/tw-sc-undecided.json"))
v = sc["vectors"][0]
want(sc["vectors_with_several_voas"] == 1 and v["verdict"] == "undecided" and v["n_voas"] == 2, "rcft same-characters: the vector is undecided")
# the template of the check is an entry to fill in; as it stands it decides nothing and is refused
t = sc["template"]
want(len(t) == 1 and t[0]["vector"] == v["vector"] and len(t[0]["voas"]) == 2 and t[0]["relations"][0]["status"] == "TO DECIDE", "the template names the vector and its two VOAs")
json.dump({"kind": "same-characters", "decided_by": "test", "decided_at": "2000-01-30", "vectors": t}, open(W + "/tw-template.json", "w"))
t[0]["relations"] = [{"voas": [g["id"] for g in t[0]["voas"]], "status": "different",
                      "evidence": {"kind": "text", "text": "V_1 contains E8 + E8 in one and D16 in the other"},
                      "reference": "the Lie algebras V_1 of the two VOAs (test)"}]
json.dump({"kind": "same-characters", "decided_by": "test", "decided_at": "2000-01-30", "vectors": t}, open(W + "/tw-decisions.json", "w"))
sys.exit(0 if ok else 1)
PY
hat=$(sha256sum < twice/rcft.db)
UT --record-decisions --decisions tw-template.json > tw-rec-template.json || true
[ "$(sha256sum < twice/rcft.db)" = "$hat" ] || fail "the unedited template was taken as a decision"
"$BIN/voa-admin" rcft same-characters --rcft twice/rcft.db > /dev/null && fail "same-characters passed after the unedited template"
UT --record-decisions --decisions tw-decisions.json > tw-rec.json
"$BIN/voa-admin" rcft same-characters --rcft twice/rcft.db > tw-sc-decided.json || fail "same-characters after the recorded decision was written"
"$PY" -c "import json, sys; d = json.load(open(sys.argv[1])); r = json.load(open(sys.argv[2])); v = d['vectors'][0]; print('recorded:', r['added'], v['relations'][0]['status'], v['relations'][0]['reference']); sys.exit(0 if d['verdicts'] == {'different': 1, 'undecided': 0, 'unknown': 0} and r['added']['relations'] == 1 and v['relations'][0]['evidence_kind'] == 'text' and d['counts']['voas'] == 8 and d['counts']['constructions'] == 10 else 1)" tw-sc-decided.json tw-rec.json || fail "the recorded decision"
S=twice/s7.db
cp "$A" "$S"
"$PY" - "$S" <<'PY' || fail "the identification with Ex(D16,1; Z2) (setup)"
import json, sqlite3, sys
c = sqlite3.connect(sys.argv[1])
n = 0
for vid, io in c.execute("SELECT id, ident_output FROM vector WHERE ident_output IS NOT NULL").fetchall():
    o = json.loads(io)
    k = o.get("construction") or {}
    if k.get("name") == "M(4,3) x V_E8^2":
        f = k["spec"]["factors"]
        ext = {"charlib": 1, "kind": "c8", "recipe": {"kind": "sce", "blocks": ["D16,1"], "generators": [[[0] * 15 + [1]]]}}
        k["spec"] = dict(k["spec"], factors=[f[0], ext])
        k["name"] = "M(4,3) x Ex(D16,1; Z2)"
        c.execute("UPDATE vector SET ident_output = ? WHERE id = ?", (json.dumps(o), vid))
        n += 1
c.commit()
sys.exit(0 if n == 1 else 1)
PY
UT --snapshot "$S" --decisions tw-decisions.json > tw-occ-identity.json
h3t=$(sha256sum < twice/rcft.db)
UT --snapshot "$S" --decisions tw-decisions.json > /dev/null
[ "$(sha256sum < twice/rcft.db)" = "$h3t" ] || fail "the construction by a proven identity a second time changed rcft.db"
"$PY" - tw-occ-identity.json twice/rcft.db <<'PY' || fail "a VOA of the vector by a proven identity"
import json, sqlite3, sys
d = json.load(open(sys.argv[1]))
c = sqlite3.connect(sys.argv[2])
e = d.get("further_constructions", [])
row = c.execute("SELECT p.name, k.how, (SELECT group_concat(identity_id) FROM construction_identity WHERE construction_id = k.id) "
                "FROM construction k JOIN voa v ON v.id = k.voa_id JOIN construction p ON p.id = v.primary_construction "
                "WHERE k.name = 'M(4,3) x Ex(D16,1; Z2)'").fetchone()
ok = (len(e) == 1 and e[0]["name"] == "M(4,3) x Ex(D16,1; Z2)" and e[0]["how"] == "identity" and "lattice-d16-plus" in e[0]["identities"]
      and d["added"]["voas"] == 0 and d["added"]["constructions"] == 1 and not d["occupied_vectors"]["pending"] and d["same_characters"]["ok"]
      and row == ("M(4,3) x V_D16+", "identity", "lattice-d16-plus") and c.execute("SELECT COUNT(*) FROM voa").fetchone()[0] == 8)
print("by identity:", [(x["name"], x["voa"], x["how"], x["identities"]) for x in e], "; stored:", row)
sys.exit(0 if ok else 1)
PY
"$BIN/voa-admin" rcft names --rcft twice/rcft.db > /dev/null || fail "rcft names at the end of step 10"
"$BIN/voa-admin" rcft counts --rcft twice/rcft.db | "$PY" -c "import json, sys; d = json.load(sys.stdin); print('counts:', d['vectors_with_a_voa'], 'vectors with a VOA,', d['voas'], 'VOAs,', d['constructions'], 'constructions'); sys.exit(0 if (d['vectors_with_a_voa'], d['voas'], d['constructions']) == (7, 8, 11) else 1)" || fail "the three counts"
echo "several VOAs on one vector: pending without a decision (a row of pending_construction), stored by --accept-on-occupied, decided by a record; a proven identity gives a further construction"
echo PASS
