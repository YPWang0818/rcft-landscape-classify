#!/usr/bin/env bash
# Kill-and-resume of polar-char-sdp: B04-00019@59/5, a checkpoint at every node boundary; the worker is SIGKILLed once a
# checkpoint holds a non-empty DFS stack, and a restarted worker (same owner) resumes from it. The final set must be the
# one of the RH bootstrap (2 vectors, `voa-admin rh run`), with attempts >= 1. Uses the db/mtc.json and catalogue of a
# smoke-test work directory (tests/e2e/smoke.sh).
#   tests/e2e/polar-resume.sh WORK     env: BIN (default build/release/bin), PYTHON (python3)
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
SRC=$(cd "${1:?usage: polar-resume.sh WORK (a tests/e2e/smoke.sh work directory)}" && pwd)
BIN=$(cd "${BIN:-$ROOT/build/release/bin}" && pwd)
PY=${PYTHON:-python3}
W=$SRC/polar-resume
rm -rf "$W"
mkdir -p "$W"
"$PY" "$ROOT/scripts/create-bootstrap-data-db.py" --out "$W/bootstrap_data.db" --mtc "$SRC/db/mtc.json" --targets B04-00019@59/5 \
    --modules polar-char-sdp > /dev/null
RUN=("$BIN/polar-char-sdp" --db "$W/bootstrap_data.db" --defaults "$ROOT/src/polar-char-sdp/defaults.yaml"
     --set "catalogue=$SRC/db/catalogue/current.db" --set "sdpb=$BIN/voa-sdpb"
     --set checkpoint_every_s=0 --owner w1 --heartbeat 5 --lease 60 --checkpoints "$W/checkpoints")
"${RUN[@]}" > "$W/run-a.log" 2>&1 &
A=$!
T0=$SECONDS
until grep -rlq '"stack":\[{' "$W/checkpoints" 2>/dev/null; do
    sleep 0.2; kill -0 "$A" 2>/dev/null || break
    if grep -q ' failed: ' "$W/run-a.log" || (( SECONDS - T0 > 600 )); then
        kill -9 "$A"; echo "FAIL: worker A failed or wrote no checkpoint"; tail -3 "$W/run-a.log"; exit 1
    fi
done
kill -9 "$A" 2>/dev/null || true
wait "$A" 2>/dev/null || true
echo "killed worker A after a checkpoint"
"${RUN[@]}" --once > "$W/run-b.log" 2>&1
"$PY" - "$W" <<'PY'
import json, sqlite3, sys
db = sqlite3.connect(sys.argv[1] + "/bootstrap_data.db")
state, attempts = db.execute("SELECT state, attempts FROM job").fetchone()
complete = db.execute("SELECT complete FROM result WHERE method = 'polar-sdp'").fetchone()[0]
pts = sorted(tuple(json.loads(a)) for (a,) in db.execute("SELECT a FROM vector"))
want = sorted([(0, 3), (2, 7)])  # = voa-admin rh run --c 59/5 on B04-00019
print(f"state {state} attempts {attempts} complete {complete} vectors {pts}")
ok = state == "done" and complete == 1 and pts == want and attempts >= 1
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
PY
