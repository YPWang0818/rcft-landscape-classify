#!/usr/bin/env bash
# End-to-end smoke test: the whole pipeline (scripts/run-pipeline.py) from the shipped Atlas records on the targets of
# tests/expected/smoke.json, in a fresh work directory: import, a catalogue of the series families and catalogue models,
# the job queue, the RH bootstrap, the scan stages (MLDE, exclusion, identification), the merge into rcft.db /
# candidates.db / archive.db and the admissible counts. Then:
#   - every target's results equal the expected ones (tests/e2e/pipeline_results.py --expected);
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
