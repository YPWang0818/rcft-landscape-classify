#!/usr/bin/env python3
"""The results of a pipeline work directory (scripts/run-pipeline.py), per target, as JSON; with --expected FILE the
comparison with the expected results (exit 1 on a difference).

    tests/e2e/pipeline_results.py WORK [--expected tests/expected/smoke.json [--ignore KEY ...]] [--write FILE]

Per target ATLAS_ID@C: `rh_vectors` and `rh_a` (the vectors of the bootstrap result, one per Aut orbit: their number
and their coordinates a), `excluded` (by test, from
archive.db), `consistent` (the space's candidate set in candidates.db, orbits), `identified` (vectors with a VOA),
`names` (the VOAs on the space, each by the name of its primary construction, sorted), `constructions` (the
constructions of those VOAs), `pending` (pending constructions on the space's vectors), `admissible`
(character_space.admissible_count), `completeness`, and the consistent vectors `a` (sorted).
"""
import argparse
import json
import pathlib
import sqlite3
import subprocess
import sys


def ro(path):
    return sqlite3.connect(f"file:{path}?mode=ro", uri=True)


def results(work: pathlib.Path) -> dict:
    db = work / "db"
    bd, rc, ar, cd = ro(db / "bootstrap_data.db"), ro(db / "rcft.db"), ro(db / "archive.db"), ro(db / "candidates.db")
    admin = str(work / "bin" / "voa-admin") if (work / "bin" / "voa-admin").exists() else "voa-admin"
    out = {}
    for rid, aid, c, key in bd.execute("SELECT r.id, m.atlas_id, t.c, t.content_key FROM result r JOIN target t ON t.id = r.target_id "
                                       "JOIN mtc m ON m.id = t.mtc_id ORDER BY m.rank, m.atlas_id, t.c"):
        rh = sorted(json.loads(a) for (a,) in bd.execute("SELECT a FROM vector WHERE result_id = ?", (rid,)))
        x = {"rh_vectors": len(rh), "rh_a": rh}
        sp = rc.execute("SELECT s.id, s.content_key, s.completeness, s.admissible_count FROM character_space s "
                        "JOIN modular_data_ref r ON r.md_id = s.md_id AND r.source = 'anyon-atlas' WHERE r.ref = ? AND s.c = ?",
                        (aid, c)).fetchone()
        if sp is None:
            x["space"] = None
            out[f"{aid}@{c}"] = x
            continue
        sid, skey, comp, adm = sp
        x["completeness"] = comp
        x["excluded"] = dict(ar.execute("SELECT test, SUM(orbits) FROM excluded_set WHERE space_key = ? GROUP BY test ORDER BY test",
                                        (skey,)).fetchall())
        row = cd.execute("SELECT orbits FROM cand_set WHERE space_key = ? AND population = 'candidates'", (skey,)).fetchone()
        x["consistent"] = row[0] if row else 0
        # rcft.db schema 8: a VOA has exactly one vector (voa_vector), shows the name of its primary construction
        # (voa_shown), and has any number of constructions; a pending construction is no VOA
        x["identified"] = rc.execute("SELECT COUNT(DISTINCT x.vector_id) FROM voa_vector x JOIN character_vector v ON v.id = x.vector_id "
                                     "WHERE v.space_id = ?", (sid,)).fetchone()[0]
        x["names"] = sorted(n for (n,) in rc.execute("SELECT o.name FROM voa_vector x JOIN voa_shown o ON o.id = x.voa_id "
                                                     "JOIN character_vector v ON v.id = x.vector_id WHERE v.space_id = ?", (sid,)))
        x["constructions"] = rc.execute("SELECT COUNT(*) FROM realization r JOIN character_vector v ON v.id = r.vector_id "
                                        "WHERE v.space_id = ?", (sid,)).fetchone()[0]
        x["pending"] = rc.execute("SELECT COUNT(*) FROM pending_construction p JOIN character_vector v ON v.id = p.vector_id "
                                  "WHERE v.space_id = ?", (sid,)).fetchone()[0]
        x["admissible"] = adm
        pts = []
        if row and row[0]:
            pts = json.loads(subprocess.run([admin, "blocks", "dump", "--db", str(db / "candidates.db"), "--space-key", skey,
                                             "--n", str(row[0] + 1)], capture_output=True, text=True, check=True).stdout)
        x["a"] = sorted(pts)
        out[f"{aid}@{c}"] = x
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("work", type=pathlib.Path)
    ap.add_argument("--expected", type=pathlib.Path)
    ap.add_argument("--write", type=pathlib.Path)
    ap.add_argument("--ignore", nargs="*", default=[], help="fields not compared (e.g. names, with another catalogue)")
    a = ap.parse_args()
    got = results(a.work)
    if a.write:
        a.write.write_text(json.dumps({"targets": got}, indent=1) + "\n")
    if not a.expected:
        print(json.dumps(got, indent=1))
        return 0
    want = json.loads(a.expected.read_text())["targets"]
    bad = []
    for t in sorted(set(want) | set(got)):
        if t not in got or t not in want:
            bad.append(f"{t}: {'missing' if t not in got else 'not expected'}")
            continue
        for k in sorted((set(want[t]) | set(got[t])) - set(a.ignore)):
            if want[t].get(k) != got[t].get(k):
                bad.append(f"{t}: {k} = {got[t].get(k)!r}, expected {want[t].get(k)!r}")
    for t, x in got.items():
        print(f"{t:18} rh {x['rh_vectors']:3}  excluded {sum((x.get('excluded') or {}).values()):2}  consistent {x.get('consistent', '-')!s:>3}  "
              f"identified {x.get('identified', '-')!s:>2}  admissible {x.get('admissible')!s:>4}  {', '.join(x.get('names', []))}")
    for b in bad:
        print("DIFF", b)
    print("PASS" if not bad else "FAIL")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main())
