#!/usr/bin/env python3
"""A consistent copy of a bootstrap_data.db for the merge (scripts/update-rcft-db.py --snapshot).

    scripts/snapshot-db.py SRC OUT [--without-parked]

Plain: `voa-admin db snapshot` (VACUUM INTO). --without-parked: a copy without the vectors of the parked results
(the results over the scan stages' vector limit, max_result_vectors; their vectors have mlde_status 'parked'). The
result rows stay, and the meta row 'omitted_vectors' lists the results whose vectors are left out; the merge stores
those spaces as `counted` (their number of candidates only). The copy is refused if a parked vector got in or
PRAGMA quick_check fails. Prints a JSON report.
"""
from __future__ import annotations

import argparse
import json
import os
import pathlib
import shutil
import sqlite3
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]


def voa_admin() -> str:
    return os.environ.get("VOA_ADMIN") or shutil.which("voa-admin") or str(ROOT / "build/release/bin/voa-admin")


def without_parked(src: str, out: str) -> dict:
    d = sqlite3.connect("file:" + out, uri=True, isolation_level=None)
    d.execute("PRAGMA journal_mode = OFF")
    d.execute("ATTACH DATABASE ? AS s", ("file:" + src + "?mode=ro",))
    d.execute("BEGIN")  # one transaction: one read snapshot of SRC
    for name, sql in d.execute("SELECT name, sql FROM s.sqlite_master WHERE type = 'table' AND name NOT LIKE 'sqlite_%'").fetchall():
        d.execute(sql)
        if name != "vector":
            d.execute(f"INSERT INTO main.{name} SELECT * FROM s.{name}")
    omitted, kept, n = [], 0, 0
    for rid, atlas, c in d.execute("SELECT r.id, m.atlas_id, t.c FROM s.result r JOIN s.target t ON t.id = r.target_id "
                                   "JOIN s.mtc m ON m.id = t.mtc_id ORDER BY r.id").fetchall():
        if d.execute("SELECT 1 FROM s.vector WHERE result_id = ? AND mlde_status = 'parked' LIMIT 1", (rid,)).fetchone():
            cnt = d.execute("SELECT COUNT(*) FROM s.vector WHERE result_id = ?", (rid,)).fetchone()[0]
            omitted.append({"result_id": rid, "atlas_id": atlas, "c": c, "vectors": cnt})
            continue
        n += d.execute("INSERT INTO main.vector SELECT * FROM s.vector WHERE result_id = ? ORDER BY id", (rid,)).rowcount
        kept += 1
    for (sql,) in d.execute("SELECT sql FROM s.sqlite_master WHERE type = 'index' AND sql IS NOT NULL").fetchall():
        d.execute(sql)
    parked_kept = d.execute("SELECT COUNT(*) FROM main.vector WHERE mlde_status = 'parked'").fetchone()[0]
    d.execute("INSERT INTO main.meta (key, value) VALUES ('omitted_vectors', ?)", (json.dumps(omitted, separators=(",", ":")),))
    d.execute("COMMIT")
    check = d.execute("PRAGMA main.quick_check").fetchone()[0]
    d.close()
    rep = {"results": kept + len(omitted), "results_with_vectors": kept, "vectors": n, "omitted": omitted,
           "parked_vectors_kept": parked_kept, "quick_check": check}
    if check != "ok" or parked_kept:
        os.unlink(out)
        sys.exit(json.dumps(rep) + "\nthe filtered snapshot is not sound: removed")
    return rep


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("src")
    ap.add_argument("out")
    ap.add_argument("--without-parked", action="store_true")
    a = ap.parse_args()
    if os.path.exists(a.out):
        sys.exit(f"{a.out} exists")
    pathlib.Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    if a.without_parked:
        rep = without_parked(a.src, a.out)
    else:
        subprocess.run([voa_admin(), "db", "snapshot", "--path", a.src, "--out", a.out], check=True)
        rep = {}
    rep.update({"snapshot": a.out, "bytes": os.path.getsize(a.out)})
    print(json.dumps(rep, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
