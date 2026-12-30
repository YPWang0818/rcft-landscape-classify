#!/usr/bin/env python3
"""Run the whole pipeline on one machine, in a work directory.

    scripts/run-pipeline.py --work DIR [--targets ATLAS_ID@C,...] [--rank-max R] [--c-min C] [--c-max C | --c-below C]
        [--catalogue full|families|PATH] [--workers 2] [--sdp-jobs 3] [--scan-workers 2] [--seed] [--counts]
        [--steps import,catalogue,queue,bootstrap,scan,merge] [--bin build/release/bin]

Every step runs with DIR as the working directory and writes under DIR/db/ (the module defaults name
db/catalogue/current.db relative to it). A step that is done is skipped when the command is run again, and the
bootstrap workers resume from their checkpoints, so an interrupted run is continued by running the same command.

  import     scripts/import-atlas.py -> db/mtc.json (the shipped Anyon Atlas records, rank <= --rank-max)
  catalogue  voa-admin catalogue build -> db/catalogue/catalogue-1.db, linked as db/catalogue/current.db:
             `full` (the series families, the catalogue models and data/catalogue/specs.json; about two hours
             and 6 GB at depth 40), `families` (no spec file; a minute), or PATH (an existing catalogue.db, linked)
  queue      scripts/create-bootstrap-data-db.py -> db/bootstrap_data.db (the targets and their jobs)
  bootstrap  --workers processes of each bootstrap module with jobs in the queue (rh-polar-char-sdp; polar-char-sdp if
             queued with create-bootstrap-data-db.py --modules), each with --sdp-jobs voa-sdpb children, until it is empty
  scan       mlde-extensions, character-exclude, simple-voa-identification (--scan-workers each), in that order
  merge      a snapshot of db/bootstrap_data.db (scripts/snapshot-db.py) merged into db/rcft.db, db/candidates.db and
             db/archive.db (scripts/update-rcft-db.py); --seed first merges the known VOAs of the catalogue
             (scripts/seed-known-voas.py); --counts then counts the admissible points of every certified box
             (scripts/archive-boxes.py --local, scripts/count-admissible.py, scripts/set-space-counts.py). The merge
             needs rcft.db at schema 8: a work directory of version 1.0 (schema 7) is migrated once with
             scripts/migrate-schema8.py (--rehearse DIR, then --apply)
Logs go to DIR/logs/. The summary (JSON) is printed at the end.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import pathlib
import sqlite3
import subprocess
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parents[1]
STEPS = ["import", "catalogue", "queue", "bootstrap", "scan", "merge"]


def log(msg: str) -> None:
    print(f"[{dt.datetime.now().strftime('%H:%M:%S')}] {msg}", file=sys.stderr, flush=True)


def run(cmd, out=None, **kw):
    log(" ".join(map(str, cmd)) + (f" > {out}" if out else ""))
    if out:
        with open(out, "w") as f:
            r = subprocess.run(list(map(str, cmd)), stdout=f, **kw)
    else:
        r = subprocess.run(list(map(str, cmd)), **kw)
    if r.returncode != 0:
        sys.exit(f"failed (exit {r.returncode}): {' '.join(map(str, cmd))}")
    return r


def workers(cmds, logs):
    """starts the commands in parallel and waits for all of them"""
    procs = []
    for cmd, lf in zip(cmds, logs):
        log(" ".join(map(str, cmd)) + f" > {lf}")
        procs.append(subprocess.Popen(list(map(str, cmd)), stdout=open(lf, "a"), stderr=subprocess.STDOUT))
    bad = [p.args for p in procs if p.wait() != 0]
    if bad:
        sys.exit(f"{len(bad)} worker(s) failed: see {', '.join(map(str, logs))}")


def job_states(db: str) -> dict:
    c = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
    try:
        return dict(c.execute("SELECT state, COUNT(*) FROM job GROUP BY state").fetchall())
    finally:
        c.close()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--work", required=True, type=pathlib.Path)
    ap.add_argument("--targets", default="", help="ATLAS_ID@C,... or @FILE (default: every target of the scope)")
    ap.add_argument("--rank-max", type=int, default=12)
    ap.add_argument("--c-min")
    ap.add_argument("--c-max")
    ap.add_argument("--c-below")
    ap.add_argument("--catalogue", default="full", help="full | families | PATH of an existing catalogue.db")
    ap.add_argument("--workers", type=int, default=2, help="rh-polar-char-sdp processes")
    ap.add_argument("--sdp-jobs", type=int, default=3, help="voa-sdpb children per bootstrap process")
    ap.add_argument("--scan-workers", type=int, default=2, help="processes per scan stage")
    ap.add_argument("--seed", action="store_true", help="merge the known VOAs of the catalogue first")
    ap.add_argument("--counts", action="store_true", help="admissible counts of the certified boxes after the merge")
    ap.add_argument("--steps", default=",".join(STEPS))
    ap.add_argument("--bin", type=pathlib.Path, default=ROOT / "build" / "release" / "bin")
    a = ap.parse_args()
    steps = [s for s in a.steps.split(",") if s]
    if set(steps) - set(STEPS):
        ap.error(f"unknown steps {sorted(set(steps) - set(STEPS))}")

    binp = a.bin.resolve()
    w = a.work.resolve()
    (w / "db" / "catalogue").mkdir(parents=True, exist_ok=True)
    (w / "logs").mkdir(exist_ok=True)
    os.chdir(w)
    os.environ["PATH"] = f"{binp}{os.pathsep}{os.environ['PATH']}"  # voa-sdpb, voa-admin for the scripts
    os.environ["VOA_ADMIN"] = str(binp / "voa-admin")
    py = sys.executable
    scripts = ROOT / "scripts"
    defaults = lambda m: ROOT / "src" / m / "defaults.yaml"
    db = "db/bootstrap_data.db"
    summary = {"work": str(w), "seconds": {}}

    def timed(step, fn):
        if step not in steps:
            return
        t0 = time.time()
        fn()
        summary["seconds"][step] = round(time.time() - t0, 1)

    def do_import():
        if pathlib.Path("db/mtc.json").exists():
            log("db/mtc.json exists: import skipped")
            return
        run([py, scripts / "import-atlas.py", "--out", "db/mtc.json", "--rank-max", a.rank_max], out="logs/import-atlas.json")

    def do_catalogue():
        cur = pathlib.Path("db/catalogue/current.db")
        if cur.exists():
            log(f"{cur} exists: catalogue step skipped")
            return
        if a.catalogue in ("full", "families"):
            out = pathlib.Path("db/catalogue/catalogue-1.db")
            cmd = [binp / "voa-admin", "catalogue", "build", "--version", "1", "--mtc", "db/mtc.json", "--out", out]
            if a.catalogue == "full":
                cmd += ["--specs", ROOT / "data" / "catalogue" / "specs.json"]
            run(cmd, out="logs/catalogue-1.report.json")
            target = out.name
        else:
            target = pathlib.Path(a.catalogue).resolve()
        if cur.is_symlink():
            cur.unlink()
        cur.symlink_to(target)

    def do_queue():
        cmd = [py, scripts / "create-bootstrap-data-db.py", "--out", db, "--mtc", "db/mtc.json", "--rank-max", a.rank_max]
        for flag, v in (("--targets", a.targets), ("--c-min", a.c_min), ("--c-max", a.c_max), ("--c-below", a.c_below)):
            if v:
                cmd += [flag, v]
        run(cmd, out="logs/queue.json")

    def do_bootstrap():
        c = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
        modules = [m for (m,) in c.execute("SELECT DISTINCT module FROM job ORDER BY module DESC")]  # rh-... before polar-...
        c.close()
        for m in modules:
            cmds = [[binp / m, "--db", db, "--defaults", defaults(m), "--set", f"jobs={a.sdp_jobs}", "--owner", f"{m}-{k}", "--once"]
                    for k in range(a.workers)]
            workers(cmds, [f"logs/{m}-{k}.log" for k in range(a.workers)])
        st = job_states(db)
        summary["jobs"] = st
        if set(st) - {"done"}:
            sys.exit(f"not every bootstrap job is done: {st} (run again to resume; see logs/*-char-sdp-*.log)")

    def do_scan():
        for m in ("mlde-extensions", "character-exclude", "simple-voa-identification"):
            cmds = [[binp / m, "--db", db, "--defaults", defaults(m), "--owner", f"{m}-{k}", "--once"] for k in range(a.scan_workers)]
            workers(cmds, [f"logs/{m}-{k}.log" for k in range(a.scan_workers)])
        c = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
        summary["vectors"] = dict(c.execute("SELECT COALESCE(verdict, 'none') || ' / ' || COALESCE(ident_status, '-'), COUNT(*) "
                                            "FROM vector GROUP BY 1").fetchall())
        parked = c.execute("SELECT COUNT(DISTINCT result_id) FROM vector WHERE mlde_status = 'parked'").fetchone()[0]
        c.close()
        summary["parked_results"] = parked

    def do_merge():
        ts = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
        snap = f"db/snapshots/{ts}.db"
        c = sqlite3.connect(f"file:{db}?mode=ro", uri=True)
        parked = c.execute("SELECT 1 FROM vector WHERE mlde_status = 'parked' LIMIT 1").fetchone()
        c.close()
        run([py, scripts / "snapshot-db.py", db, snap] + (["--without-parked"] if parked else []), out=f"logs/snapshot-{ts}.json")
        common = ["--rcft", "db/rcft.db", "--archive", "db/archive.db", "--candidates", "db/candidates.db",
                  "--catalogue", "db/catalogue/current.db", "--mtc", "db/mtc.json"]
        if a.seed:
            run([py, scripts / "seed-known-voas.py", "--catalogue", "db/catalogue/current.db", "--mtc", "db/mtc.json",
                 "--out-dir", "db/seed", "--apply", "--jobs", a.scan_workers, "--"] + common, out=f"logs/seed-{ts}.json")
        run([py, scripts / "update-rcft-db.py", "--snapshot", snap] + common, out=f"logs/merge-{ts}.json")
        rep = json.loads(pathlib.Path(f"logs/merge-{ts}.json").read_text())
        summary["merge"] = {k: rep[k] for k in ("added", "updated", "deleted")} | {
            k: len(rep[k]) for k in ("merged", "blocked", "conflicts", "refused_deletions")} | {
            "pending_constructions": len(rep.get("occupied_vectors", {}).get("pending", [])),
            "same_characters_ok": rep.get("same_characters", {}).get("ok")}
        if rep.get("counts"):  # three different numbers: vectors with a VOA, VOAs, constructions
            summary["counts"] = {k: rep["counts"].get(k) for k in ("vectors_with_a_voa", "voas", "constructions")}
        if a.counts:
            run([py, scripts / "archive-boxes.py", "--local", db, "--archive", "db/archive.db"], out=f"logs/boxes-{ts}.json")
            run([py, scripts / "count-admissible.py", "run", f"logs/admissible-{ts}.jsonl", "--rcft", "db/rcft.db",
                 "--archive", "db/archive.db", "--mtc", "db/mtc.json", "--catalogue", "db/catalogue/current.db",
                 "--min-rank", 2, "--max-rank", a.rank_max, "--lo", 1, "--hi", 24, "--jobs", a.scan_workers],
                out=f"logs/admissible-{ts}.json")
            run([py, scripts / "count-admissible.py", "counts", f"logs/admissible-{ts}.jsonl", f"logs/counts-{ts}.json",
                 "--rcft", "db/rcft.db"], out=f"logs/counts-{ts}.report.json")
            run([py, scripts / "set-space-counts.py", "--rcft", "db/rcft.db", "--counts", f"logs/counts-{ts}.json"],
                out=f"logs/set-counts-{ts}.json")

    timed("import", do_import)
    timed("catalogue", do_catalogue)
    timed("queue", do_queue)
    timed("bootstrap", do_bootstrap)
    timed("scan", do_scan)
    timed("merge", do_merge)
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
