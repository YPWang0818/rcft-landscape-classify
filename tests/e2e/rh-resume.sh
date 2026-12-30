#!/usr/bin/env bash
# Kill-and-resume of rh-polar-char-sdp: B03-00019@33/2 with a 60 s budget (the job yields between window rounds); the
# worker is SIGKILLed at KILL_AFTER s (default 100: after the first round's checkpoint) and a restarted worker (same
# owner: it releases the dead incarnation's lease) resumes from the checkpoint. The final vector set must equal the
# expected one (tests/expected/smoke.json), and at most the windows in flight may be solved twice. Uses the db/mtc.json
# and catalogue of a smoke-test work directory (tests/e2e/smoke.sh).
#   tests/e2e/rh-resume.sh WORK     env: BIN (default build/release/bin), PYTHON (python3), KILL_AFTER (100)
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
SRC=$(cd "${1:?usage: rh-resume.sh WORK (a tests/e2e/smoke.sh work directory)}" && pwd)
BIN=$(cd "${BIN:-$ROOT/build/release/bin}" && pwd)
PY=${PYTHON:-python3}
KILL_AFTER=${KILL_AFTER:-100}
TARGET=B03-00019@33/2
W=$SRC/rh-resume
rm -rf "$W"
mkdir -p "$W"
"$PY" "$ROOT/scripts/create-bootstrap-data-db.py" --out "$W/bootstrap_data.db" --mtc "$SRC/db/mtc.json" --targets "$TARGET" \
    --modules rh-polar-char-sdp --budget-s rh-polar-char-sdp=60 > /dev/null
RUN=("$BIN/rh-polar-char-sdp" --db "$W/bootstrap_data.db" --defaults "$ROOT/src/rh-polar-char-sdp/defaults.yaml"
     --set "catalogue=$SRC/db/catalogue/current.db" --set "sdpb=$BIN/voa-sdpb"
     --set checkpoint_every_s=10 --owner w1 --heartbeat 5 --lease 60 --checkpoints "$W/checkpoints")
"${RUN[@]}" > "$W/run-a.log" 2>&1 &
A=$!
sleep "$KILL_AFTER"
kill -9 "$A" 2>/dev/null || true
wait "$A" 2>/dev/null || true
echo "killed worker A after $KILL_AFTER s"
"${RUN[@]}" --once > "$W/run-b.log" 2>&1
"$PY" - "$W" "$ROOT/tests/expected/smoke.json" "$TARGET" <<'PY'
import json, sqlite3, sys
db = sqlite3.connect(sys.argv[1] + "/bootstrap_data.db")
state, rounds, attempts = db.execute("SELECT state, rounds, attempts FROM job").fetchone()
complete = db.execute("SELECT complete FROM result").fetchone()[0]
pts = sorted(json.loads(a) for (a,) in db.execute("SELECT a FROM vector"))
want = json.load(open(sys.argv[2]))["targets"][sys.argv[3]]["rh_a"]
print(f"state {state} rounds {rounds} attempts {attempts} complete {complete} vectors {len(pts)} expected {len(want)} same {pts == want}")
ok = state == "done" and complete == 1 and pts == want and attempts >= 1 and rounds >= 1
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
PY
NA=$(grep -c 'window (' "$W/run-a.log" || true); NB=$(grep -c 'window (' "$W/run-b.log" || true)
echo "windows solved: A $NA, B $NB"
[ "$NA" -ge 1 ] || { echo "FAIL: the kill came before the first checkpoint"; exit 1; }
[ $((NA + NB)) -le 9 ] || { echo "FAIL: the checkpoint was not used"; exit 1; }
