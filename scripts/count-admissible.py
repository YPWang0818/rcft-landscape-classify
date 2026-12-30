#!/usr/bin/env python3
"""Admissible counts of the rcft.db spaces from their certified boxes (archive.db rh_box, scripts/archive-boxes.py).

    scripts/count-admissible.py run OUT.jsonl [--rcft db/rcft.db] [--archive db/archive.db] [--mtc db/mtc.json]
                                [--catalogue db/catalogue/current.db] [--min-rank 2] [--max-rank 12] [--lo 1] [--hi 8]
                                [--all] [--jobs 4] [--timeout 21600]
    scripts/count-admissible.py counts OUT.jsonl COUNTS.json [--rcft db/rcft.db]
    then: scripts/set-space-counts.py --rcft db/rcft.db --counts COUNTS.json (--dry-run to see it)

run: `voa-admin rh run --box FILE --count-only 1` on every space with min-rank <= rank <= max-rank and lo < c <= hi that
has a box in archive.db (rh_box) and no admissible_count yet (--all: also those that have one). Every point of the box
with integral, non-negative Virasoro multiplicities through q^30 is counted, before gluing, as vectors (not orbits).
A space holding seeded vectors is counted like any other. One line per space in OUT.jsonl ({space_key, label, c,
positive, depth, complete, seconds} or {..., error}); spaces already in OUT.jsonl are skipped (resumable); the workers
are spawned, not forked, so they do not carry the parent's boxes. An open-sided box is closed by rh::lp_box first, as
the module does.
A space without a box (the bootstrap found it empty before any window: inconsistent constraints, a coordinate fixed to
a value that is not a non-negative integer, or an exact LP without points) gets `voa-admin rh run` without a box and
with no SDP solver (--sdpb /bin/false): only the presolve and the exact LP run, and the count 0 is taken only when they
prove the space empty; a space that would need windows is reported, not counted.
counts: the counts file for set-space-counts.py (admissible_depth = the depth, admissible_source 'rh-box'), complete
runs only; the others are reported.
"""
import argparse
import json
import multiprocessing
import os
import pathlib
import shutil
import sqlite3
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction

ROOT = pathlib.Path(__file__).resolve().parents[1]
BIN = pathlib.Path(os.environ.get("VOA_ADMIN") or shutil.which("voa-admin") or ROOT / "build" / "release" / "bin" / "voa-admin")


def one(job):
    key, label, c, box, rec, timeout, cat = job
    with tempfile.TemporaryDirectory() as d:
        bf = pathlib.Path(d) / "box.json"
        t0 = time.time()
        if box is None:  # no box: presolve and exact LP only (no SDP solver); counted only if they prove the space empty
            cmd = [str(BIN), "rh", "run", "--c", c, "--sdpb", "/bin/false", "--jobs", "1", "--catalogue", cat]
        else:
            bf.write_text(box)
            cmd = [str(BIN), "rh", "run", "--c", c, "--box", str(bf), "--count-only", "1", "--catalogue", cat]
        try:
            r = subprocess.run(cmd, input=rec, capture_output=True, text=True, timeout=timeout)
        except subprocess.TimeoutExpired:
            return {"space_key": key, "label": label, "c": c, "error": f"timeout {timeout} s"}
    if r.returncode != 0:
        return {"space_key": key, "label": label, "c": c, "error": r.stderr.strip()[-400:]}
    out = json.loads(r.stdout.strip().splitlines()[-1])
    if box is None and not (out.get("empty") and out.get("positive") == 0 and out.get("complete")):
        return {"space_key": key, "label": label, "c": c, "error": "no box and not empty at the presolve: " + json.dumps(out)[:300]}
    return {"space_key": key, "label": label, "c": c, "positive": out["positive"], "depth": out.get("depth", 30), "complete": out["complete"],
            "stopped": out.get("stopped", ""), "empty": out.get("empty"), "closed_by_lp": out.get("closed_by_lp"),
            "seconds": round(time.time() - t0, 2)}


def run(a):
    rc = sqlite3.connect(f"file:{a.rcft}?mode=ro", uri=True)
    ar = sqlite3.connect(f"file:{a.archive}?mode=ro", uri=True)
    mtc = {x["atlas_id"]: x for x in json.loads(pathlib.Path(a.mtc).read_text())["records"]}
    boxes = {k: b for k, b in ar.execute("SELECT space_key, box FROM rh_box")}
    done = set()
    if os.path.exists(a.out):
        for line in open(a.out):
            x = json.loads(line)
            if "error" not in x:
                done.add(x["space_key"])
    cat = str(pathlib.Path(a.catalogue).resolve())
    jobs, summary = [], {"catalogue": cat, "in_range": 0, "have_count": 0, "done_before": 0, "no_box": [], "open_box": []}
    for key, label, c, rank, atlas, adm in rc.execute(
            "SELECT s.content_key, s.label, s.c, m.rank, r.ref, s.admissible_count FROM character_space s "
            "JOIN modular_data m ON m.id = s.md_id JOIN modular_data_ref r ON r.md_id = m.id AND r.source = 'anyon-atlas' ORDER BY s.id"):
        x = Fraction(c)
        if not (a.min_rank <= rank <= a.max_rank) or not (a.lo < x <= a.hi):
            continue
        summary["in_range"] += 1
        if adm is not None and not a.all:
            summary["have_count"] += 1
            continue
        if key in done:
            summary["done_before"] += 1
            continue
        if key not in boxes:
            summary["no_box"].append(label)   # run through the presolve and the exact LP only (see above)
            jobs.append((key, label, c, None, json.dumps(mtc[atlas]), min(a.timeout, 1800), cat))
            continue
        if any(t[3] is None for t in json.loads(boxes[key])):
            summary["open_box"].append(label)
        jobs.append((key, label, c, boxes[key], json.dumps(mtc[atlas]), a.timeout, cat))
    summary["to_run"] = len(jobs)
    print(json.dumps(summary), flush=True)
    del boxes, mtc, done  # the jobs carry what they need; spawned workers do not inherit the parent's memory
    t0 = time.time()
    with open(a.out, "a") as out, ProcessPoolExecutor(a.jobs, mp_context=multiprocessing.get_context("spawn")) as ex:
        futs = [ex.submit(one, j) for j in jobs]
        for n, f in enumerate(as_completed(futs), 1):
            out.write(json.dumps(f.result()) + "\n")
            out.flush()
            if n % 50 == 0 or n == len(futs):
                print(f"{n}/{len(futs)} spaces, {time.time() - t0:.0f} s", file=sys.stderr, flush=True)
    return 0


def counts(a):
    rc = sqlite3.connect(f"file:{a.rcft}?mode=ro", uri=True)
    have = {k for (k,) in rc.execute("SELECT content_key FROM character_space")}
    spaces, bad, latest = [], [], {}
    for line in open(a.out):  # the last line of a space wins (a rerun supersedes an earlier error)
        x = json.loads(line)
        latest[x["space_key"]] = x
    for x in latest.values():
        if "error" in x or not x["complete"]:
            bad.append(x)
            continue
        if x["space_key"] not in have:
            bad.append({**x, "error": "space not in rcft.db"})
            continue
        spaces.append({"space_key": x["space_key"], "admissible_count": x["positive"], "admissible_depth": str(x["depth"]),
                       "admissible_source": "rh-box", "space": x["label"]})
    pathlib.Path(a.counts).write_text(json.dumps({"source": "rh-box count-only (voa-admin rh run --box --count-only 1)", "spaces": spaces}, indent=0))
    print(json.dumps({"written": len(spaces), "not_written": bad[:20], "not_written_n": len(bad)}, indent=1))
    return 1 if bad else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("out")
    c = sub.add_parser("counts")
    c.add_argument("out")
    c.add_argument("counts")
    for p in (r, c):
        p.add_argument("--rcft", default="db/rcft.db")
    r.add_argument("--archive", default="db/archive.db")
    r.add_argument("--mtc", default="db/mtc.json")
    r.add_argument("--catalogue", default="db/catalogue/current.db")
    r.add_argument("--min-rank", type=int, default=2)
    r.add_argument("--max-rank", type=int, default=12)
    r.add_argument("--lo", type=Fraction, default=Fraction(1))
    r.add_argument("--hi", type=Fraction, default=Fraction(8))
    r.add_argument("--all", action="store_true", help="also spaces that already have an admissible_count")
    r.add_argument("--jobs", type=int, default=4)
    r.add_argument("--timeout", type=int, default=21600)
    a = ap.parse_args()
    return run(a) if a.cmd == "run" else counts(a)


if __name__ == "__main__":
    sys.exit(main())
