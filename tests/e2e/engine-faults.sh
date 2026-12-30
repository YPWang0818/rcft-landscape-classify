#!/usr/bin/env bash
# Engine fault-injection test, with plain processes on this machine.
#
#   tests/e2e/engine-faults.sh [BIN_DIR]
#
# 20 jobs of the voa-sleep module (6 s of work each, budgets of 4 s so every job needs two rounds) run
# on 4 workers while we kill -9 one (crash), SIGSTOP another that holds a lease past that lease (a paused
# process), SIGTERM a third (a graceful stop), and let some jobs abort() themselves. Pass criteria:
#   - every job ends `done`, none `failed`/`incomplete`, and there is exactly one result per job
#     (result has UNIQUE (target, method, algo_version): a double completion would have failed);
#   - budget yields happened (most jobs need two rounds) and the paused worker's late writes were
#     fenced off (its log says "lease lost"); restarted workers released their own leases.
set -euo pipefail
BIN=${1:-build/release/bin}
BIN=$(cd "$BIN" && pwd)
W=$(mktemp -d -t voa-e2e-XXXX)
trap 'kill $(jobs -p) 2>/dev/null || true; rm -rf "$W"' EXIT
DB=$W/bootstrap_data.db
"$BIN/voa-admin" db seed-test --path "$DB" --targets 20 --module sleep --budget 4 --params '{"seconds": 6, "step": 1}' >/dev/null
# Jobs 3 and 11 abort once, after 2 s of work in a run.
python3 - "$DB" <<'EOF'
import sqlite3, sys
con = sqlite3.connect(sys.argv[1])
con.execute("UPDATE job SET params = '{\"seconds\": 6, \"step\": 1, \"crash_after\": 2}' WHERE id IN (3, 11)")
con.commit()
EOF
start() {  # start NAME: one worker with a short lease so the paused one loses it quickly
  "$BIN/voa-sleep" --db "$DB" --owner "$1" --poll 1 --heartbeat 1 --lease 10 --max-attempts 5 \
      >>"$W/$1.log" 2>&1 &
  echo $!
}
P1=$(start w1); P2=$(start w2); P3=$(start w3); P4=$(start w4)
sleep 3
# The worker to pause must hold a lease (else it has nothing to lose): take one that is running a job now.
PS=2
for _ in $(seq 1 20); do
  holder=$(python3 -c 'import sqlite3,sys; r=sqlite3.connect(sys.argv[1]).execute("SELECT lease_owner FROM job WHERE state = ? AND lease_owner IS NOT NULL ORDER BY lease_owner LIMIT 1", ("running",)).fetchone(); print(r[0] if r else "")' "$DB")
  if [ -n "$holder" ]; then pv=P${holder#w}; if kill -0 "${!pv}" 2>/dev/null; then PS=${holder#w}; break; fi; fi
  sleep 0.5
done
others=(); for n in 1 2 3 4; do [ "$n" != "$PS" ] && others+=("$n"); done
CR=${others[0]}; TM=${others[1]}                 # the crash and the graceful stop: two of the other workers
pid() { local v=P$1; echo "${!v}"; }
# A worker may already have aborted itself (crash_after jobs): every injection tolerates that.
kill -9 "$(pid $CR)" 2>/dev/null || true        # crash
kill -STOP "$(pid $PS)" 2>/dev/null || true     # paused past its 10 s lease (it holds one)
kill -TERM "$(pid $TM)" 2>/dev/null || true     # graceful stop
sleep 2; eval "P$CR=\$(start w$CR)"            # restart under the same name: releases its lease
sleep 1; eval "P$TM=\$(start w$TM)"
sleep 12; kill -CONT "$(pid $PS)" 2>/dev/null || true   # resumes with a stale lease
# Restart any worker that aborted (crash_after) until every job is finished.
for _ in $(seq 1 120); do
  st=$("$BIN/voa-admin" db status --path "$DB")
  left=$(python3 -c 'import json,sys; j=json.load(sys.stdin)["jobs"].get("sleep",{}); print(j.get("queued",0)+j.get("running",0))' <<<"$st")
  [ "$left" = 0 ] && break
  for n in 1 2 3 4; do
    pv=P$n
    if ! kill -0 "${!pv}" 2>/dev/null; then eval "P$n=\$(start w$n)"; fi
  done
  sleep 1
done
kill -TERM "$P1" "$P2" "$P3" "$P4" 2>/dev/null || true
wait 2>/dev/null || true
python3 - "$DB" "$W" <<'EOF'
import glob, json, sqlite3, sys
con = sqlite3.connect(sys.argv[1])
states = dict(con.execute("SELECT state, COUNT(*) FROM job GROUP BY state").fetchall())
results = con.execute("SELECT COUNT(*), COUNT(DISTINCT target_id) FROM result").fetchone()
rounds = con.execute("SELECT SUM(rounds), MAX(attempts), SUM(attempts) FROM job").fetchone()
logs = "".join(open(f).read() for f in glob.glob(sys.argv[2] + "/w*.log"))
summary = {"states": states, "results": results[0], "distinct_targets": results[1],
           "total_rounds": rounds[0], "max_attempts": rounds[1], "total_attempts": rounds[2],
           "lease_lost_logged": "lease lost" in logs, "released_logged": "released" in logs,
           "reclaimed_logged": "reclaimed" in logs}
print(json.dumps(summary, indent=1))
# Budget yields: a job interrupted by a crash/stop resumes with checkpointed progress and may finish
# inside its next budget, so not every job yields; most do.
ok = (states == {"done": 20} and results == (20, 20) and rounds[0] >= 10 and summary["lease_lost_logged"]
      and summary["released_logged"])
print("ENGINE-FAULTS:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
EOF
