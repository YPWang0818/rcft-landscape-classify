#!/usr/bin/env python3
"""Create or extend a bootstrap_data.db (the job queue of the pipeline) from db/mtc.json.

    scripts/create-bootstrap-data-db.py --out PATH [--scope config/scope.yaml] [--mtc db/mtc.json]
        [--rank-min 2] [--rank-max R] [--c-min C] [--c-max C | --c-below C] [--modules rh-polar-char-sdp,...]
        [--budget-s rh-polar-char-sdp=14400,polar-char-sdp=43200] [--targets ATLAS_ID@C,...] [--dry-run]

Targets: every pseudo-unitary modular datum of the scope gets one rung of its ladder c = c0 + 8k in each
window (lo, hi] of the scope (default (0, 8], (8, 16], (16, 24]). Rungs with c <= classification_c_max
(minimal models, the c = 1 list) and rank-1 data (the N_P = 1 classification) are not bootstrap targets.
--c-min / --c-max / --c-below keep the rungs with c > C / c <= C / c < C: e.g. --c-below 24 leaves out c = 24,
--c-max 8 keeps 1 < c <= 8. Jobs are queued in the scope's order (rank, then c), one per target and module
(default: the scope's `methods`). Running the script again adds only what is new.
Content keys: target = sha256("<md content key>@<c>").
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pathlib
import sqlite3
import sys
import time
from fractions import Fraction

import yaml

ROOT = pathlib.Path(__file__).resolve().parents[1]


def target_key(md_key: str, c: Fraction) -> str:
    return hashlib.sha256(f"{md_key}@{c}".encode()).hexdigest()


def rungs(c_mod8: Fraction, windows, cmin_exclusive: Fraction):
    """The ladder points c = c0 + 8k inside the windows, above the classification range."""
    out = []
    for lo, hi in windows:
        lo, hi = Fraction(lo), Fraction(hi)
        k = 0
        while True:
            c = c_mod8 + 8 * k
            if c > hi:
                break
            if lo < c <= hi and c > cmin_exclusive:
                out.append(c)
            k += 1
    return sorted(set(out))


def lagrangian_algebras(r):
    """The Atlas Lagrangian algebras of a record that are certain: a condensate of rank 1 (the condensation is
    holomorphic), flagged guaranteed and matched; multiplicities moved to the canonical order (exact validation is
    done by lib/exclude at use)."""
    out = []
    cond = r.get("atlas", {}).get("condensations", {}).get("condensation", {})
    for alg in cond.get("algebras", []):
        if not alg.get("flags", {}).get("guaranteed") or alg.get("state") != "matched":
            continue
        if not any(c.get("rank") == 1 for c in alg.get("condensates", [])):
            continue
        n = [0] * r["rank"]
        for i, m in enumerate(alg["multiplicities"]):
            n[r["atlas_to_canonical"][i]] = m
        if n not in out:
            out.append(n)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--scope", default=str(ROOT / "config" / "scope.yaml"))
    ap.add_argument("--mtc", default="db/mtc.json")
    ap.add_argument("--rank-min", type=int, default=2)
    ap.add_argument("--rank-max", type=int, default=None)
    ap.add_argument("--c-min", default=None, help="only rungs with c > C")
    ap.add_argument("--c-max", default=None, help="only rungs with c <= C")
    ap.add_argument("--c-below", default=None, help="only rungs with c < C (e.g. 24: leave c = 24 out)")
    ap.add_argument("--modules", default="")
    ap.add_argument("--budget-s", default="rh-polar-char-sdp=14400,polar-char-sdp=43200")
    ap.add_argument("--targets", default="", help="only these targets: ATLAS_ID@C,... or @FILE holding that list")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    scope = yaml.safe_load(open(a.scope))
    rank_max = a.rank_max or scope["mtc"]["rank_max"]
    cmin = Fraction(scope.get("classification_c_max", 1))
    budgets = dict(kv.split("=") for kv in a.budget_s.split(",") if kv)
    modules = [m for m in a.modules.split(",") if m] or list(scope.get("methods", []))

    recs = json.load(open(a.mtc))["records"]
    picked, targets = [], []
    for r in recs:
        if not r["pseudo_unitary"] or not (a.rank_min <= r["rank"] <= rank_max):
            continue
        cs = rungs(Fraction(r["c_mod8"]), scope["windows"], cmin)
        if a.c_min is not None:
            cs = [c for c in cs if c > Fraction(a.c_min)]
        if a.c_max is not None:
            cs = [c for c in cs if c <= Fraction(a.c_max)]
        if a.c_below is not None:
            cs = [c for c in cs if c < Fraction(a.c_below)]
        for c in cs:
            targets.append((r, c, target_key(r["content_key"], c)))
        picked.append(r)
    if a.targets.startswith("@"):
        a.targets = pathlib.Path(a.targets[1:]).read_text().strip()
    if a.targets:
        want = {(x.split("@")[0], Fraction(x.split("@")[1])) for x in a.targets.split(",") if x}
        targets = [t for t in targets if (t[0]["atlas_id"], t[1]) in want]
        if len(targets) != len(want):
            sys.exit(f"--targets: {len(want) - len(targets)} of the requested targets are not in scope")
    targets.sort(key=lambda t: (t[0]["rank"], t[1], t[2]))
    summary = {"mtc_in_scope": len(picked), "targets": len(targets), "modules": modules,
               "per_rank": {}}
    for r, c, _ in targets:
        summary["per_rank"][r["rank"]] = summary["per_rank"].get(r["rank"], 0) + 1
    if a.dry_run:
        print(json.dumps(summary, indent=1))
        return 0

    out = pathlib.Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(out)
    if not con.execute("SELECT 1 FROM sqlite_master WHERE name = 'job'").fetchone():
        con.executescript((ROOT / "schema" / "bootstrap_data.sql").read_text())
        con.execute("INSERT OR REPLACE INTO meta (key, value) VALUES ('kind', 'bootstrap_data')")
    now = int(time.time())
    used = {rid for r, _, _ in targets for rid in [r["content_key"]]}
    for r in picked:
        if r["content_key"] not in used:
            continue
        con.execute("INSERT OR IGNORE INTO mtc (content_key, atlas_id, rank, conductor, c_mod8, h, s_hat, dual, fusion, "
                    "automorphisms, lagrangian) VALUES (?,?,?,?,?,?,?,?,?,?,?)",
                    (r["content_key"], r["atlas_id"], r["rank"], r["N"], r["c_mod8"], json.dumps(r["h"]),
                     json.dumps(r["S"], separators=(",", ":")), json.dumps(r["dual"]), json.dumps(r["fusion"]),
                     json.dumps(r["automorphisms"]) if "automorphisms" in r else None, json.dumps(lagrangian_algebras(r))))
    pos = con.execute("SELECT COALESCE(MAX(queue_pos), 0) FROM job").fetchone()[0]
    new_jobs = 0
    for r, c, key in targets:
        mid = con.execute("SELECT id FROM mtc WHERE content_key = ?", (r["content_key"],)).fetchone()[0]
        con.execute("INSERT OR IGNORE INTO target (content_key, mtc_id, c, priority) VALUES (?,?,?,?)",
                    (key, mid, str(c), 0))
        tid = con.execute("SELECT id FROM target WHERE content_key = ?", (key,)).fetchone()[0]
        for m in modules:
            if con.execute("SELECT 1 FROM job WHERE module = ? AND target_id = ?", (m, tid)).fetchone():
                continue
            pos += 1
            con.execute("INSERT INTO job (module, target_id, params, state, queue_pos, budget_s, created_at, updated_at) "
                        "VALUES (?, ?, '{}', 'queued', ?, ?, ?, ?)", (m, tid, pos, int(budgets.get(m, 14400)), now, now))
            new_jobs += 1
    con.commit()
    summary["new_jobs"] = new_jobs
    summary["output"] = str(out)
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
