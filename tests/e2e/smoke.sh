#!/usr/bin/env bash
# End-to-end smoke test: the whole pipeline (scripts/run-pipeline.py) from the shipped Atlas records on the targets of
# tests/expected/smoke.json, in a fresh work directory: import, a catalogue of the series families and catalogue models,
# the job queue, the RH bootstrap, the scan stages (MLDE, exclusion, identification), the merge into rcft.db /
# candidates.db / archive.db and the admissible counts. Then:
#   - every target's results equal the expected ones (tests/e2e/pipeline_results.py --expected);
#   - rcft.db (schema 8) passes `voa-admin rcft same-characters`, and `rcft counts` gives one VOA with one construction
#     per identified vector; the identification returns groups of matching constructions (counted, the list cut where
#     it says so, M(4,3) x V_D16+ beside M(4,3) x V_E8^2), and the merge report lists the other groups it did not store;
#   - merging the same snapshot again leaves rcft.db and candidates.db byte-identical and merges nothing.
# About 15 minutes on 6 cores (the RH searches of B03-00019@33/2 and B02-00000@106/5 dominate).
#   tests/e2e/smoke.sh [WORKDIR]       env: BIN (default build/release/bin), PYTHON (python3), WORKERS (3), SDP_JOBS (1),
#                                      CATALOGUE (families | full | PATH of a catalogue.db)
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
W=${1:-$(mktemp -d -t rlc-smoke-XXXX)}
BIN=$(cd "${BIN:-$ROOT/build/release/bin}" && pwd)
PY=${PYTHON:-python3}
EXP=$ROOT/tests/expected/smoke.json
fail() { echo "FAIL: $*"; exit 1; }
mkdir -p "$W"
W=$(cd "$W" && pwd)
rm -rf "$W/db" "$W/logs"
ln -sfn "$BIN" "$W/bin"
TARGETS=$("$PY" -c "import json, sys; print(','.join(json.load(open(sys.argv[1]))['targets']))" "$EXP")
T0=$SECONDS
"$PY" "$ROOT/scripts/run-pipeline.py" --work "$W" --bin "$BIN" --targets "$TARGETS" --catalogue "${CATALOGUE:-families}" \
    --workers "${WORKERS:-3}" --sdp-jobs "${SDP_JOBS:-1}" --scan-workers 2 --counts > "$W/summary.json" 2> "$W/pipeline.log" ||
    { tail -20 "$W/pipeline.log"; fail "the pipeline"; }
echo "pipeline: $((SECONDS - T0)) s"
"$PY" -c "import json, sys; d = json.load(open(sys.argv[1])); print('steps (s):', d['seconds']); print('merge:', d['merge'])" "$W/summary.json"
IGN=()
[ "${CATALOGUE:-families}" = families ] || IGN=(--ignore names)  # another catalogue may name a VOA by another construction
PATH=$BIN:$PATH "$PY" "$ROOT/tests/e2e/pipeline_results.py" "$W" --expected "$EXP" --write "$W/results.json" "${IGN[@]}" ||
    fail "results differ from $EXP"

# schema 8 and the groups of the identification
"$PY" - "$W" "$EXP" "$BIN/voa-admin" <<'PY' || fail "schema 8 checks"
import glob, json, sqlite3, subprocess, sys
W, exp, admin = sys.argv[1:4]
want = json.load(open(exp))["targets"]
ok = True
def check(cond, what):
    global ok
    print(("ok   " if cond else "FAIL ") + what)
    ok = ok and cond
r = subprocess.run([admin, "rcft", "same-characters", "--rcft", W + "/db/rcft.db"], capture_output=True, text=True)
sc = json.loads(r.stdout)
counts = json.loads(subprocess.run([admin, "rcft", "counts", "--rcft", W + "/db/rcft.db"], capture_output=True, text=True, check=True).stdout)
n = sum(x.get("identified", 0) for x in want.values())
check(r.returncode == 0 and sc["ok"] and sc["vectors_with_several_voas"] == 0 and sc["pending_constructions"] == 0,
      "rcft same-characters passes: no vector with several VOAs, nothing pending")
check((counts["vectors_with_a_voa"], counts["voas"], counts["constructions"]) == (n, n, n),
      f"rcft counts: {counts['vectors_with_a_voa']} vectors with a VOA, {counts['voas']} VOAs, {counts['constructions']} constructions (expected {n} each)")
# every identified vector: the groups are counted, the list is cut exactly when it says so, the stored construction is
# the chosen group's (the identification returns groups, not a winner)
bd = sqlite3.connect(f"file:{W}/db/bootstrap_data.db?mode=ro", uri=True)
groups_ok, twin, nid = True, None, 0
for (out,) in bd.execute("SELECT ident_output FROM vector WHERE ident_output IS NOT NULL"):
    o = json.loads(out)
    if not o.get("identified"):
        continue
    nid += 1
    g = o["groups"]
    groups_ok = groups_ok and o["n_groups"] >= len(g) >= 1 and o["truncated"] == (o["n_groups"] > len(g)) and o["other_groups"] == o["n_groups"] - 1
    groups_ok = groups_ok and o["construction"]["name"] == g[o["construction"]["group"]]["name"] and sum(x["n_constructions"] for x in g) <= o["n_matches"]
    if o["construction"]["name"] == "M(4,3) x V_E8^2":
        twin = [x["name"] for x in g[:2]]
check(groups_ok and nid == n, f"the groups of the {nid} identifications are consistent")
check(twin == ["M(4,3) x V_E8^2", "M(4,3) x V_D16+"], f"M(4,3) x V_D16+ is a group beside M(4,3) x V_E8^2 (first groups: {twin})")
first = sorted(glob.glob(W + "/logs/merge-*.json"))[0]
og = json.load(open(first)).get("other_groups") or {}
full = json.load(open(og["full_list"])) if og.get("full_list") else {"vectors": []}
listed = {v["voa"]: [x.get("name") for x in v["other"]] for v in full["vectors"]}
check(og.get("vectors") == len(full["vectors"]) > 0 and "M(4,3) x V_D16+" in listed.get("M(4,3) x V_E8^2", []),
      f"the merge report lists the other groups ({og.get('vectors')} vectors, {og.get('other_groups')} groups), not stored and not pending")
sys.exit(0 if ok else 1)
PY

# the same snapshot again: nothing changes
SNAP=$(ls "$W"/db/snapshots/*.db | head -1)
h() { sha256sum "$W/db/rcft.db" "$W/db/candidates.db" | cut -d' ' -f1 | tr '\n' ' '; }
H1=$(h)
(cd "$W" && PATH=$BIN:$PATH "$PY" "$ROOT/scripts/update-rcft-db.py" --snapshot "$SNAP" > "$W/merge-again.json" 2> "$W/merge-again.log") ||
    fail "the second merge"
[ "$(h)" = "$H1" ] || fail "merging the snapshot again changed rcft.db or candidates.db"
"$PY" - "$W/merge-again.json" <<'PY' || fail "the second merge reports changes"
import json, sys
d = json.load(open(sys.argv[1]))
added = {k: v for k, v in d["added"].items() if v}
print(f"merge again: {len(d['merged'])} merged, {d.get('unchanged', 0)} unchanged, added {added}; rcft.db and candidates.db byte-identical")
sys.exit(0 if not d["merged"] and not added and not d["blocked"] and not d["conflicts"] else 1)
PY
echo "PASS ($((SECONDS - T0)) s, work directory $W)"
