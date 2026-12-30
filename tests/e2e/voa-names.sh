#!/usr/bin/env bash
# The checks of the VOA names on real data:
#   (1) every TeX form compiles with pdflatex (amsmath, amssymb; skipped when pdflatex is not installed): the names the
#       naming function gives to every construction of an rcft.db, to every theory of a catalogue and to the series
#       families;
#   (2) `voa-admin rcft names` on that rcft.db: the TeX form exactly when the name parses, pure-text descriptions, no
#       shared name inside a character space, the family of the construction, every stored name the function's, no VOA
#       stored twice.
#   tests/e2e/voa-names.sh RCFT_DB CATALOGUE_DB [WORKDIR]   (opened read-only)   env: BIN, PYTHON
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
R=${1:?usage: voa-names.sh RCFT_DB CATALOGUE_DB [WORKDIR]}
CAT=${2:?usage: voa-names.sh RCFT_DB CATALOGUE_DB [WORKDIR]}
W=${3:-$(mktemp -d)}
mkdir -p "$W"
ADMIN=$(cd "${BIN:-$ROOT/build/release/bin}" && pwd)/voa-admin
PY=${PYTHON:-python3}
fail() { echo "FAIL: $*"; exit 1; }
"$PY" - "$R" "$CAT" "$W/specs.json" <<'PY'
import json, sqlite3, sys
specs = []
c = sqlite3.connect(f"file:{sys.argv[1]}?mode=ro", uri=True)
specs += [{"key": "rcft:" + l, "spec": json.loads(s)} for l, s in c.execute("SELECT label, construction FROM voa ORDER BY id")]
if sys.argv[2]:
    k = sqlite3.connect(f"file:{sys.argv[2]}?mode=ro", uri=True)
    specs += [{"key": f"catalogue:{i}", "spec": json.loads(s)} for i, s in k.execute("SELECT id, spec FROM theory ORDER BY id")]
json.dump(specs, open(sys.argv[3], "w"))
PY
"$ADMIN" charlib names < "$W/specs.json" > "$W/names.json"
"$ADMIN" catalogue families > "$W/families.json"
"$PY" - "$W/names.json" "$W/families.json" "$W/names.tex" <<'PY' || fail "names"
import json, sys
d = json.load(open(sys.argv[1]))
fam = json.load(open(sys.argv[2]))
tex = sorted({x["name_tex"] for x in d["names"] if x["name_tex"]} | {e["name_tex"] for e in fam if e.get("name_tex")})
desc = [x for x in d["names"] if x["name_tex"] is None]
with open(sys.argv[3], "w") as f:
    f.write("\\documentclass{article}\n\\usepackage{amsmath,amssymb}\n\\usepackage[a4paper,margin=1cm]{geometry}\n\\begin{document}\n\\sloppy\n")
    for t in tex:
        f.write("\\noindent$" + t + "$\\par\n")
    f.write("\\end{document}\n")
print(f"{len(d['names'])} constructions, {len(tex)} distinct TeX forms, {len(desc)} described")
for x in desc:
    print("  described:", x["key"], x["name"], x["error"])
PY
if command -v pdflatex > /dev/null; then
    (cd "$W" && timeout 900 pdflatex -halt-on-error -interaction=nonstopmode names.tex > pdflatex.log 2>&1) ||
        { grep -A3 '^!' "$W/pdflatex.log" | head -20; fail "a TeX form does not compile (pdflatex, $W/pdflatex.log)"; }
    echo "pdflatex: every TeX form compiles ($W/names.pdf)"
else
    echo "pdflatex: not installed, the TeX forms are not compiled"
fi
ver=$("$PY" -c "import sqlite3, sys; print(sqlite3.connect(f'file:{sys.argv[1]}?mode=ro', uri=True).execute(\"SELECT value FROM meta WHERE key = 'schema_version'\").fetchone()[0])" "$R")
if [ "$ver" -ge 4 ]; then
    "$ADMIN" rcft names --rcft "$R" > "$W/check.json" || { "$PY" -c "import json, sys; print(json.dumps(json.load(open(sys.argv[1]))['failures'])[:2000])" "$W/check.json"; fail "voa-admin rcft names"; }
    "$PY" -c "import json, sys; r = json.load(open(sys.argv[1])); print('rcft names:', r['named'], 'named,', len(r['described']), 'described,', r['with_discriminator'], 'with a discriminator,', len(r['stored_twice']), 'VOAs stored twice; no failure')" "$W/check.json"
else
    echo "rcft names: $R is at schema $ver (names by doc/voa-names.md from schema 4): skipped"
fi
