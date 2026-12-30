#!/usr/bin/env bash
# `voa-admin vvmf space --with-fundamental` (Xi computed once per space) equals the two calls `vvmf fundamental` and
# `vvmf space`: the space fields are the same, and its "fundamental" is the fundamental output without the Xi
# certificate and h_rows (at the top level). Data: B04-00022@111/5 (no resonance), B05-00004@10 (resonant), at depth 30.
#   tests/e2e/vvmf-space-once.sh MTC_JSON     (e.g. the db/mtc.json of scripts/import-atlas.py)   env: BIN, PYTHON
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
MTC=${1:?usage: vvmf-space-once.sh MTC_JSON}
BIN=$(cd "${BIN:-$ROOT/build/release/bin}" && pwd)
"${PYTHON:-python3}" - "$MTC" "$BIN/voa-admin" <<'PY'
import json, subprocess, sys
recs = {r["atlas_id"]: r for r in json.load(open(sys.argv[1]))["records"]}
def admin(rec, *args):
    r = subprocess.run([sys.argv[2], "vvmf", *args], input=json.dumps(rec), capture_output=True,
                       text=True, check=True)
    return json.loads(r.stdout)
resonant = []
for aid, c in (("B04-00022", "111/5"), ("B05-00004", "10")):
    rec = recs[aid]
    fm = admin(rec, "fundamental", "--c", c)
    sp = admin(rec, "space", "--c", c, "--depth", "30")
    one = admin(rec, "space", "--c", c, "--depth", "30", "--with-fundamental")
    f1 = one.pop("fundamental")
    assert one == sp, f"{aid}@{c}: space fields differ"
    fm.pop("xi_certificate")
    assert fm.pop("h_rows") == one["h_rows"], f"{aid}@{c}: h_rows differ"
    assert f1 == fm, f"{aid}@{c}: fundamental differs"
    resonant.append(bool(fm["resonant"]))
assert resonant == [False, True], f"fixtures: expected one plain and one resonant space, got {resonant}"
try:
    admin(recs["B04-00022"], "fundamental", "--c", "111/5", "--with-fundamental")
    sys.exit("--with-fundamental must be refused outside vvmf space")
except subprocess.CalledProcessError:
    pass
print("vvmf-space-once: ok")
PY
