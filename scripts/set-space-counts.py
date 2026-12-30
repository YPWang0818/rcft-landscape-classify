#!/usr/bin/env python3
"""Write the counts of character spaces into rcft.db, and check them.

    set-space-counts.py --rcft db/rcft.db --counts counts.json [--dry-run] [--replace]
    set-space-counts.py --rcft db/rcft.db --check [--max-rank 12] [--max-c 24] [--candidates <next to rcft.db>]

counts.json: {"source": "...", "spaces": [{"space_key": "<character_space.content_key>",
                                           "admissible_count": N, "admissible_depth": "all"|"30", "admissible_source": "rh-box",
                                           "candidate_count": M, "candidate_state": "exact"|"pending"}, ...]}
(scripts/count-admissible.py counts writes the admissible fields). An entry may carry the admissible fields (all
three), the candidate fields, or both. Every space must exist. A value that differs from a stored one is refused
unless --replace (a count is not silently changed); the candidate fields are written only on counted spaces without a
candidate set. One transaction; the table's CHECKs hold the rest. Prints a JSON report.

admissible_count: the integer points of the certified box whose characters have integral, non-negative Virasoro
multiplicities through q^depth, before gluing (vectors, not orbits). candidate_count: the orbits of Aut(datum) on the
candidates; for a space with a candidate set in candidates.db it is the set's (the merge writes it).

--check (read-only): coverage of the spaces with rank <= max-rank, 0 < c < max-c (every one has an admissible count,
except c <= 1, where it is not applicable), the counted spaces still pending, the invariant that the vectors stored
for a space (its candidate set's one-by-one count) are at most its admissible count, and that candidate_count = the
set's orbits and viable_count = the viable set's orbits <= candidate_count. Exit 1 when an invariant fails.
"""
import pathlib
import argparse
import json
import sqlite3
import sys
from fractions import Fraction

ADM = ("admissible_count", "admissible_depth", "admissible_source")
CAND = ("candidate_count", "candidate_state")


def write(args):
    spec = json.loads(open(args.counts).read())
    rc = sqlite3.connect(args.rcft, timeout=600)
    rc.execute("PRAGMA foreign_keys = ON")
    have = int(rc.execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone()[0])
    if have < 6:
        sys.exit(f"{args.rcft} is at schema {have}: this script needs 6 or later")
    report = {"source": spec.get("source"), "entries": len(spec["spaces"]), "set": {"admissible": 0, "candidate": 0},
              "unchanged": 0, "refused": [], "missing": [], "not_counted": []}
    seen = set()
    with rc:
        for e in spec["spaces"]:
            key = e["space_key"]
            if key in seen:
                sys.exit(f"{key}: listed twice")
            seen.add(key)
            row = rc.execute("SELECT id, label, completeness, " + ", ".join(ADM + CAND) + " FROM character_space WHERE content_key = ?",
                             (key,)).fetchone()
            if row is None:
                report["missing"].append(key)
                continue
            sid, label, comp = row[:3]
            old = dict(zip(ADM + CAND, row[3:]))
            src = rc.execute("SELECT candidate_source FROM character_space WHERE id = ?", (sid,)).fetchone()[0] if have >= 7 else None
            sets = {}
            if any(f in e for f in ADM):
                if not all(f in e for f in ADM):
                    sys.exit(f"{label}: the admissible fields go together ({', '.join(ADM)})")
                sets.update({f: e[f] for f in ADM})
            if any(f in e for f in CAND):
                if src is not None:
                    report.setdefault("from_set", []).append(label)  # the count follows the candidate set
                elif comp != "counted":
                    report["not_counted"].append(label)
                else:
                    sets.update({f: e[f] for f in CAND if f in e})
            changed = {f: v for f, v in sets.items() if old[f] != v}
            if not changed:
                report["unchanged"] += 1
                continue
            clash = {f: [old[f], v] for f, v in changed.items() if old[f] is not None and f != "candidate_state"
                     and not (f == "candidate_count" and old["candidate_state"] == "pending")}
            if clash and not args.replace:
                report["refused"].append({"space": label, "changes": clash})
                continue
            rc.execute("UPDATE character_space SET " + ", ".join(f"{f} = ?" for f in changed) + " WHERE id = ?", (*changed.values(), sid))
            report["set"]["admissible"] += any(f in changed for f in ADM)
            report["set"]["candidate"] += any(f in changed for f in CAND)
        if args.dry_run or report["refused"] or report["missing"]:
            rc.rollback()
            report["written"] = False
        else:
            report["written"] = True
    print(json.dumps(report, indent=1))
    return 1 if (report["refused"] or report["missing"]) else 0


def check(args):
    rc = sqlite3.connect(f"file:{args.rcft}?mode=ro", uri=True)
    v7 = int(rc.execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone()[0]) >= 7
    sets = {}
    if v7:
        cp = args.candidates or str(pathlib.Path(args.rcft).resolve().parent / "candidates.db")
        cc = sqlite3.connect(f"file:{cp}?mode=ro", uri=True)
        rows = cc.execute("SELECT space_key, population, orbits, one_by_one, same_as FROM cand_set").fetchall()
        for key, pop, orbits, obo, same in rows:
            sets[(key, pop)] = (orbits, obo, same)
        for k, (orbits, obo, same) in list(sets.items()):  # an alias counts as the set it stands for
            if same:
                sets[k] = sets[(k[0], same)]
    rows = rc.execute("SELECT s.id, s.label, s.c, m.rank, s.completeness, s.admissible_count, s.admissible_depth, s.admissible_source, "
                      "s.candidate_count, s.candidate_state, (SELECT COALESCE(SUM(orbit_size), 0) FROM character_vector v WHERE v.space_id = s.id), "
                      "s.content_key, " + ("s.viable_count" if v7 else "NULL") + " FROM character_space s JOIN modular_data m ON m.id = s.md_id").fetchall()
    out = {"spaces": 0, "admissible": {}, "missing_admissible": [], "counted": {}, "pending": [], "counted_under_limit": [],
           "over_admissible": [], "count_not_set": [], "viable_wrong": []}
    for sid, label, c, rank, comp, adm, depth, src, cand, state, vec, key, glu in rows:
        if v7 and (key, "candidates") in sets:  # the candidates are the set's points
            orbits, obo = sets[(key, "candidates")][:2]
            vec = obo if obo is not None else orbits
            if cand != orbits:
                out["count_not_set"].append({"space": label, "candidate_count": cand, "set": orbits})
            g = sets.get((key, "viable"))
            if (g[0] if g else None) != glu or (glu is not None and glu > orbits):
                out["viable_wrong"].append({"space": label, "viable_count": glu, "set": g[0] if g else None, "candidates": orbits})
        c = Fraction(c)
        if rank > args.max_rank or not (0 < c < args.max_c):
            continue
        out["spaces"] += 1
        if c <= 1:
            out["admissible"]["not applicable (c <= 1)"] = out["admissible"].get("not applicable (c <= 1)", 0) + 1
        elif adm is None:
            out["missing_admissible"].append(label)
        else:
            k = f"{src} depth {depth}"
            out["admissible"][k] = out["admissible"].get(k, 0) + 1
            if vec > adm:
                out["over_admissible"].append({"space": label, "vectors": vec, "admissible": adm})
        if comp == "counted":
            out["counted"][state or "no state"] = out["counted"].get(state or "no state", 0) + 1
            if state != "exact":
                out["pending"].append(label)
            elif cand <= 200000:
                out["counted_under_limit"].append({"space": label, "candidates": cand})
    for k in ("missing_admissible", "pending"):
        out[k + "_n"] = len(out[k])
        out[k] = out[k][:50]
    for k in ("count_not_set", "viable_wrong"):
        out[k + "_n"] = len(out[k])
        out[k] = out[k][:50]
    print(json.dumps(out, indent=1))
    return 1 if (out["over_admissible"] or out["count_not_set"] or out["viable_wrong"]) else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rcft", required=True)
    ap.add_argument("--counts")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--replace", action="store_true")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--max-rank", type=int, default=12)
    ap.add_argument("--max-c", type=Fraction, default=Fraction(24))
    ap.add_argument("--candidates", default=None, help="candidates.db (default: next to rcft.db)")
    args = ap.parse_args()
    if args.check:
        return check(args)
    if not args.counts:
        ap.error("--counts or --check")
    return write(args)


if __name__ == "__main__":
    sys.exit(main())
