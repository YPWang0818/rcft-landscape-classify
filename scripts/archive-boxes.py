#!/usr/bin/env python3
"""Copy the certified boxes of the RH searches of a bootstrap_data.db into archive.db (table rh_box).

    scripts/archive-boxes.py --local db/bootstrap_data.db [--checkpoints DIR] [--host local] [--archive db/archive.db]
        [--dry-run]

A space's vector list is every integer point of its certified box that passes the exact tests, so the box (a few
intervals) together with the datum and c regenerates the list (`voa-admin rh run --c C --box FILE < record`). The box
is not in the result row: it lives in the last checkpoint file of the job (<checkpoints>/<module>-<job>/e<epoch>/
state.<n>.bin, JSON, phase "select"; --checkpoints defaults to the checkpoints/ directory next to the database, where
the workers write them unless told otherwise).
Only a job in phase "select" has a certified box (the selection starts when the box is complete); a job still
certifying is skipped and reported. One row per (space, host): the same box again changes nothing; a later job of
the same space replaces the row of an earlier one. The boxes feed scripts/count-admissible.py. The report (JSON) is
printed.
"""
from __future__ import annotations

import argparse
import json
import pathlib
import re
import sqlite3
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parents[1]
MODULE = "rh-polar-char-sdp"

JOBS_SQL = """SELECT j.id, j.state, j.checkpoint, t.content_key, m.atlas_id, t.c, j.code_version,
        (SELECT r.params_hash FROM result r WHERE r.job_id = j.id LIMIT 1)
        FROM job j JOIN target t ON t.id = j.target_id JOIN mtc m ON m.id = t.mtc_id WHERE j.module = ?"""


def local_jobs(db: pathlib.Path) -> list[dict]:
    c = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    try:
        return [dict(zip(("job", "state", "checkpoint", "space_key", "atlas_id", "c", "code_version", "params_hash"), row))
                for row in c.execute(JOBS_SQL, (MODULE,))]
    finally:
        c.close()


def ensure_table(ar: sqlite3.Connection) -> bool:
    """Creates rh_box in an archive.db that lacks it (the statement of schema/archive.sql); True if it was missing."""
    if ar.execute("SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'rh_box'").fetchone():
        return False
    m = re.search(r"CREATE TABLE rh_box \(.*?\n\);", (ROOT / "schema" / "archive.sql").read_text(), re.S)
    assert m, "schema/archive.sql has no rh_box table"
    ar.execute(m.group(0))
    return True


def last_state(ckdir: pathlib.Path, job: dict) -> pathlib.Path | None:
    """The job's final checkpoint file: the one its row names, else the newest file of its directory."""
    key = f"{MODULE}-{job['job']}"
    if job.get("checkpoint"):
        rel = job["checkpoint"].split("/checkpoints/", 1)[-1]
        if (ckdir / rel).is_file():
            return ckdir / rel
    files = sorted((ckdir / key).glob("e*/state.*.bin"), key=lambda f: (int(f.parent.name[1:]), int(f.name.split(".")[1])))
    return files[-1] if files else None


def import_boxes(ar: sqlite3.Connection, host: str, jobs: list[dict], ckdir: pathlib.Path, now: int) -> dict:
    rep = {"host": host, "jobs": len(jobs), "added": 0, "unchanged": 0, "replaced": [], "kept_newer": [], "no_checkpoint": [],
           "not_certified": [], "with_coordinates": 0, "without_coordinates": 0}
    for job in sorted(jobs, key=lambda j: j["job"]):
        tag = f"{job['atlas_id']}@{job['c']} (job {job['job']})"
        f = last_state(ckdir, job)
        if f is None:
            rep["no_checkpoint"].append(tag)
            continue
        state = json.loads(f.read_text())
        if state.get("phase") != "select":
            rep["not_certified"].append(tag)
            continue
        box = state["box_state"]["box"]
        for b in box:
            assert len(b) == 4 and all(isinstance(x, int) for x in b[:3]) and (b[3] is None or isinstance(b[3], int)), (tag, b)
        rep["with_coordinates" if box else "without_coordinates"] += 1
        text, ref = json.dumps(box, separators=(",", ":")), f"{host}:job/{job['job']}"
        old = ar.execute("SELECT job_ref, box FROM rh_box WHERE space_key = ? AND host = ?", (job["space_key"], host)).fetchone()
        if old and old[1] == text:
            rep["unchanged"] += 1
            continue
        if old and int(old[0].rsplit("/", 1)[1]) > job["job"]:
            rep["kept_newer"].append(tag)
            continue
        ar.execute("INSERT OR REPLACE INTO rh_box (space_key, host, job_ref, box, params_hash, code_version, archived_at) "
                   "VALUES (?, ?, ?, ?, ?, ?, ?)", (job["space_key"], host, ref, text, job.get("params_hash"), job.get("code_version"), now))
        if old:
            rep["replaced"].append(f"{tag}: {old[0]} {old[1]} -> {text}")
        else:
            rep["added"] += 1
    return rep


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--local", type=pathlib.Path, required=True, metavar="BOOTSTRAP_DATA_DB")
    ap.add_argument("--checkpoints", type=pathlib.Path, help="default: checkpoints/ next to the database")
    ap.add_argument("--host", default="local", help="the name stored with the boxes (rh_box.host)")
    ap.add_argument("--archive", type=pathlib.Path, default=pathlib.Path("db/archive.db"))
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    ckdir = a.checkpoints or a.local.resolve().parent / "checkpoints"
    sources = [(a.host, local_jobs(a.local), ckdir)]
    ar = sqlite3.connect(a.archive, timeout=30, isolation_level=None)  # explicit transaction below
    report = {"archive": str(a.archive), "dry_run": a.dry_run, "table_created": False, "hosts": []}
    try:
        ar.execute("BEGIN IMMEDIATE")
        report["table_created"] = ensure_table(ar)
        now = int(time.time())
        for host, jobs, ckdir in sources:
            report["hosts"].append(import_boxes(ar, host, jobs, ckdir, now))
        report["rows"] = ar.execute("SELECT COUNT(*) FROM rh_box").fetchone()[0]
        ar.execute("ROLLBACK" if a.dry_run else "COMMIT")
    except BaseException:
        if ar.in_transaction:
            ar.execute("ROLLBACK")
        raise
    print(json.dumps(report, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
