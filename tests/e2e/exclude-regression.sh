#!/usr/bin/env bash
# Regression of the exclusion tests: the second-moment algebra search at c > 16. B06-00001@56/3, a = [0,0,0,2,33]
# (dim V_1 = 240) once ran for over 400 s while c_Sugawara and the rank were bounded separately; with the joint bound
# it takes about a second. The vector is consistent, and its first algebra is D8,1 + D8,1. Uses the db/mtc.json and
# catalogue of a smoke-test work directory (tests/e2e/smoke.sh).
#   tests/e2e/exclude-regression.sh WORK     env: BIN (default build/release/bin), PYTHON (python3)
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
SRC=$(cd "${1:?usage: exclude-regression.sh WORK (a tests/e2e/smoke.sh work directory)}" && pwd)
BIN=$(cd "${BIN:-$ROOT/build/release/bin}" && pwd)
PY=${PYTHON:-python3}
W=$(mktemp -d)
trap 'rm -rf "$W"' EXIT
echo '[[0,0,0,2,33]]' > "$W/slow.json"
"$PY" -c "import json, sys; print(json.dumps(next(r for r in json.load(open(sys.argv[1]))['records'] if r['atlas_id'] == 'B06-00001')))" \
    "$SRC/db/mtc.json" > "$W/rec.json"
timeout 120 "$BIN/voa-admin" exclude vectors --c 56/3 --catalogue "$SRC/db/catalogue/current.db" --points "$W/slow.json" \
    < "$W/rec.json" > "$W/out.json"
"$PY" - "$W/out.json" <<'PY'
import json, sys
v = json.load(open(sys.argv[1]))["vectors"][0]
sm = v["data"]["second_moment"]
ok = v["verdict"] == "consistent" and sm["n1"] == 240 and sm["algebras"][0] == ["D8,1", "D8,1"]
print(f"c > 16 search: {v['verdict']}, dim V1 {sm['n1']}, first algebra {sm['algebras'][0]}")
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
PY
