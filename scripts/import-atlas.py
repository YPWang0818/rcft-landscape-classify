#!/usr/bin/env python3
"""Import the shipped Anyon Atlas records (data/atlas/) into db/mtc.json, the input of the pipeline.

    scripts/import-atlas.py [--atlas data/atlas] [--out db/mtc.json] [--rank-max 12] [--jobs 4]

Selects the bosonic records the Atlas tags "Pseudo-unitary", puts each in the canonical exact form
(`voa-admin mtc normalise`) and validates it exactly (`voa-admin mtc check`). The mathematics is in
voa-admin; this script only selects, fans out to parallel processes and writes the result.
Please cite the Atlas (arXiv:2610.25439) and its record ids when you use these data.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import pathlib
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

ROOT = pathlib.Path(__file__).resolve().parents[1]


def voa_admin() -> str:
    exe = os.environ.get("VOA_ADMIN") or shutil.which("voa-admin") or str(ROOT / "build/release/bin/voa-admin")
    if not os.path.exists(exe):
        sys.exit(f"voa-admin not found ({exe}): build the project or set VOA_ADMIN")
    return exe


def run_parallel(exe: str, argv: list[str], recs: list[dict], jobs: int) -> list[dict]:
    """Feeds the records (JSON lines) to `jobs` voa-admin processes; returns their output rows."""
    parts = [recs[k::jobs] for k in range(jobs)]

    def one(part):
        text = "".join(json.dumps(r) + "\n" for r in part)
        p = subprocess.run([exe] + argv, input=text, capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(f"voa-admin {' '.join(argv)} exited with {p.returncode}: {p.stderr[-2000:]}")
        return [json.loads(line) for line in p.stdout.splitlines() if line.strip()]

    with ThreadPoolExecutor(jobs) as pool:
        return [row for rows in pool.map(one, [p for p in parts if p]) for row in rows]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--atlas", default=str(ROOT / "data" / "atlas"))
    ap.add_argument("--out", default="db/mtc.json")
    ap.add_argument("--rank-max", type=int, default=12)
    ap.add_argument("--jobs", type=int, default=min(4, os.cpu_count() or 1))
    a = ap.parse_args()

    atlas = pathlib.Path(a.atlas)
    source = json.loads((atlas / "SOURCE.json").read_text())
    recs = []
    for m in source["members"]:
        if m["rank"] > a.rank_max:
            continue
        with gzip.open(atlas / m["file"], "rt") as f:
            recs += [r for r in json.load(f)["records"]
                     if "Pseudo-unitary" in r["propertiesAndRealizations"]["propertyTags"]]
    recs.sort(key=lambda r: -r["identifiers"]["rank"])  # deal the expensive records first
    exe = voa_admin()
    print(f"normalising and checking {len(recs)} records with {a.jobs} processes", file=sys.stderr, flush=True)
    rows = run_parallel(exe, ["mtc", "normalise"], recs, a.jobs)
    checks = {v.get("id"): v for v in run_parallel(exe, ["mtc", "check"], recs, a.jobs)}

    errors = [{"atlas_id": r.get("atlas_id"), "error": r["error"]} for r in rows if "error" in r]
    rows = [r for r in rows if "error" not in r]
    for r in rows:
        v = checks.get(r["atlas_id"])
        r["validation"] = None if v is None else {"ok": v.get("ok"), "failures": v.get("failures", [])}
    rows.sort(key=lambda r: (r["rank"], r["atlas_id"]))
    failing = [r["atlas_id"] for r in rows if not (r["validation"] or {}).get("ok")]
    # source.files[0]: the Atlas download (rcft.db records its sha256 and generation time)
    meta = {"generator": "scripts/import-atlas.py", "source": {"files": [source["download"]]}, "citation": source["citation"],
            "scope": {"kind": "bosonic", "rank_max": a.rank_max, "pseudo_unitary_only": True},
            "records": len(rows), "errors": errors, "validation_failures": failing,
            "conventions": "S is S_hat = S/S_00 in Q(zeta_N), power-basis coefficients; h = twists mod 1; "
                           "canonical order [vacuum | self-dual | pair representatives | conjugates]; "
                           "atlas_to_canonical[i] = canonical position of Atlas object i; the 'atlas' block keeps "
                           "Atlas indices"}
    out = pathlib.Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as f:
        f.write('{"meta": ' + json.dumps(meta) + ', "records": [\n')
        f.write(",\n".join(json.dumps(r) for r in rows) + "\n]}\n")
    print(json.dumps({"records": len(rows), "errors": len(errors), "validation_failures": len(failing),
                      "output": str(out)}, indent=1))
    return 1 if errors or failing else 0


if __name__ == "__main__":
    sys.exit(main())
