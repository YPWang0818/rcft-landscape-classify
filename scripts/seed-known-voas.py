#!/usr/bin/env python3
"""Seed the known VOAs of the catalogue into rcft.db.

    scripts/seed-known-voas.py [--catalogue db/catalogue/current.db] [--mtc db/mtc.json] [--out-dir db/seed]
        [--jobs 4] [--shards 40] [--apply [--dry-run]] [-- UPDATE-RCFT-DB OPTIONS ...]

`voa-admin rcft seed` builds the merge plan in --jobs parallel shards, on a private copy of the binary so a rebuild
cannot replace it mid-run. The plan covers:
- every catalogue theory on an in-scope datum with 0 < c <= 24;
- the classification spaces (the rung c in (0, 1] of every datum, and the rank-one datum at c = 8, 16, 24).
For each space it computes Xi from the exact S and the Xi certificate. For each theory it reads a off the characters
and checks that Xi P(a) equals them exactly to depth 30. Theories with equal characters are one vector, and every one
of them is in the plan: the merge places each (one VOA by construction or by a proven identity, VOAs that the record
of decisions calls different, or a pending construction; see scripts/update-rcft-db.py).

Seeded spaces are `classification` (c <= 1, rank one) or `partial`; a later bootstrap merge must keep every seeded
vector and turns `partial` into `bootstrap`. The shards are combined into <out-dir>/seed-<ts>.plan.json and a summary is
printed. With --apply, scripts/update-rcft-db.py --seed-plan merges the plan (labels append-only, idempotent); the
options after `--` (e.g. --rcft, --archive, --no-backup) are passed on to it.
"""
from __future__ import annotations

import argparse
import fractions
import os
import hashlib
import sqlite3
import collections
import datetime as dt
import json
import pathlib
import shutil
import subprocess
import sys
import tempfile
import time

ROOT = pathlib.Path(__file__).resolve().parents[1]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--catalogue", default="db/catalogue/current.db")
    ap.add_argument("--mtc", default="db/mtc.json")
    ap.add_argument("--out-dir", default="db/seed")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--shards", type=int, default=40)
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--dry-run", action="store_true", help="with --apply: what the merge would do")
    ap.add_argument("rest", nargs="*", help="after --: options of scripts/update-rcft-db.py")
    args = ap.parse_args()
    out_dir = pathlib.Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ts = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    work = pathlib.Path(tempfile.mkdtemp(prefix="seed-", dir=out_dir))
    admin = work / "voa-admin"
    shutil.copy2(os.environ.get("VOA_ADMIN") or shutil.which("voa-admin") or ROOT / "build" / "release" / "bin" / "voa-admin", admin)
    # Each shard gets only the data of its own spaces (a voa-admin parsing a large db/mtc.json whole holds several GB).
    # The grouping and hashing follow voa-admin rcft seed: (datum, c) of the catalogue theories, the classification rungs.
    doc = json.loads(pathlib.Path(args.mtc).read_text())
    recs = {r["content_key"]: r for r in doc["records"]}
    groups = set()
    cat = sqlite3.connect(f"file:{args.catalogue}?mode=ro", uri=True)
    for md, c in cat.execute("SELECT md_content_key, c FROM theory WHERE md_content_key IS NOT NULL AND row_map IS NOT NULL"):
        q = fractions.Fraction(c)
        if 0 < q <= 24 and md in recs:
            groups.add((md, q))
    for k, r in recs.items():
        c0 = fractions.Fraction(r["c_mod8"])
        if 0 < c0 <= 1:
            groups.add((k, c0))
        if r["rank"] == 1:
            groups.update((k, fractions.Fraction(c)) for c in (8, 16, 24))
    per = [set() for _ in range(args.shards)]
    for md, q in groups:
        cs = str(q.numerator) if q.denominator == 1 else f"{q.numerator}/{q.denominator}"
        per[int(hashlib.sha256(f"{md}@{cs}".encode()).hexdigest()[:8], 16) % args.shards].add(md)
    for k in range(args.shards):
        (work / f"mtc-{k}.json").write_text(json.dumps({"meta": doc["meta"], "records": [recs[m] for m in sorted(per[k])]}))
    del doc, recs
    pending = list(range(args.shards))
    running = {}
    failed = []
    while pending or running:
        while pending and len(running) < args.jobs:
            k = pending.pop(0)
            f = open(work / f"shard-{k}.json", "w")
            running[k] = (subprocess.Popen([str(admin), "rcft", "seed", "--catalogue", args.catalogue, "--mtc", str(work / f"mtc-{k}.json"),
                                            "--shard", f"{k}/{args.shards}"], stdout=f, stderr=open(work / f"shard-{k}.err", "w")), f)
        for k, (p, f) in list(running.items()):
            if p.poll() is not None:
                f.close()
                del running[k]
                if p.returncode:
                    failed.append(k)
                print(f"shard {k}/{args.shards} done (rc {p.returncode}); {len(pending)} queued, {len(running)} running", file=sys.stderr)
        if running:
            time.sleep(2)
    if failed:
        sys.exit(f"seed shards failed: {failed} (see {work}/shard-<k>.err)")
    plan = None
    for k in range(args.shards):
        part = json.loads((work / f"shard-{k}.json").read_text())
        if plan is None:
            plan = {**part, "shard": f"all {args.shards}", "results": []}
        plan["results"] += part["results"]
    path = out_dir / f"seed-{ts}.plan.json"
    path.write_text(json.dumps(plan) + "\n")
    shutil.rmtree(work)
    # summary
    s = collections.Counter()
    for r in plan["results"]:
        s[f"spaces {r['completeness']}"] += 1
        s["spaces blocked"] += not r["mergeable"]
        s["vectors"] += len(r["vectors"])
        s["constructions"] += sum(len(v["voas"]) for v in r["vectors"])  # several on a vector can be one VOA or several
        s["theories rejected"] += len(r.get("rejected", []))
        for v in r["vectors"]:
            s[f"vectors {v['status']}"] += 1
    print(json.dumps({"plan": str(path), "summary": dict(sorted(s.items())),
                      "blocked": [{"atlas_id": r["atlas_id"], "c": r["c"], "why": r["blocked"]} for r in plan["results"] if not r["mergeable"]],
                      "rejected": [{"atlas_id": r["atlas_id"], "c": r["c"], **x} for r in plan["results"] for x in r.get("rejected", [])]},
                     indent=1))
    if args.apply:
        cmd = [sys.executable, str(ROOT / "scripts" / "update-rcft-db.py"), "--seed-plan", str(path), "--catalogue", args.catalogue,
               "--mtc", args.mtc] + [x for x in args.rest if x != "--"]
        if args.dry_run:
            cmd.append("--dry-run")
        return subprocess.run(cmd).returncode
    return 0


if __name__ == "__main__":
    sys.exit(main())
