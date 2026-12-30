#!/usr/bin/env python3
"""rcft.db 7 -> 8: a row of `voa` becomes one VOA and its constructions rows of `construction`.

    scripts/migrate-schema8.py --rehearse DIR [--rcft db/rcft.db] [--archive db/archive.db] [--now ISO]
    scripts/migrate-schema8.py --apply          [--rcft db/rcft.db] [--archive db/archive.db] [--now ISO] [--no-backup]
    scripts/migrate-schema8.py                  the checks before, and what would be done: nothing is written

Version 1.0 of this repository wrote rcft.db at schema 7, where a row of `voa` is one construction and nothing says
whether two rows on one character vector are one VOA. Schema 8 holds VOAs (`voa`), their constructions
(`construction`, each with how it is known to be its VOA), the realizations of the constructions, what is recorded
about several VOAs of one vector (`vector_relation`, `voa_invariant`), the proven identities and the constructions
that nothing places (`pending_construction`). Every other table is the same, row by row; candidates.db and archive.db
are not changed. scripts/update-rcft-db.py refuses a schema-7 rcft.db: migrate it once with this script.

This script only orchestrates: the migration itself is `voa-admin rcft migrate-voas` (one transaction; C++), the
comparison `scripts/compare-schema7-8.py`.

--rehearse DIR  VACUUM INTO copies of rcft.db and archive.db into DIR (the originals are opened read-only), then
                everything below on the copies, twice from the same schema-7 copy: the two results must be the same file
                content. Nothing outside DIR is written.
--apply         on rcft.db itself: a copy <db dir>/backups/rcft-pre-schema8-<ts>.db first (the comparison needs it;
                archive.db is only read). With --no-backup that copy is a temporary file next to rcft.db, removed when
                every step passed and kept (and named in the report) when one failed.
Neither         the checks "before" only. A dry run never migrates.
VOA_IDENTITIES must not be set: the migration writes the identity table into the database as the proven identities,
so it takes the table built into voa-admin only (this script and `voa-admin rcft migrate-voas` both refuse).

Steps: (before) `rcft same-characters` on schema 7 must exit 0: the migration refuses an undecided vector (several rows
on one vector that nothing records as one VOA or as different VOAs; the record built into voa-admin is
data/voa/same-characters.json, --decisions FILE gives another); (migrate) `rcft migrate-voas`; (after) PRAGMA
quick_check and foreign_key_check, `rcft same-characters`, `rcft names` (the migration changes no name of a schema-7
row), `rcft groups`, `rcft twice` (nothing to merge), `rcft counts`, `set-space-counts.py --check`,
`compare-schema7-8.py` (nothing lost), and `migrate-voas` again (nothing written).
On a failure after the migration with --apply, the file is NOT restored by this script: the schema-7 copy is named in
the report; look at what failed, then copy it back over rcft.db.
The report goes to <dir of rcft.db>/merge-reports/<ts>-schema8.json (the rehearsal: DIR/schema8-report.json).
Exit 0 only when every step passed. A file already at schema 8: the checks "after" only, nothing written.
"""
import argparse
import datetime as dt
import hashlib
import json
import os
import pathlib
import resource
import shutil
import sqlite3
import subprocess
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parents[1]
VOA_ADMIN = pathlib.Path(os.environ.get("VOA_ADMIN") or shutil.which("voa-admin") or ROOT / "build" / "release" / "bin" / "voa-admin")


def run(*cmd, ok=(0,)):
    """a command, its JSON output (or text), exit code, wall seconds and the peak memory of the child"""
    t = time.time()
    before = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    r = subprocess.run([str(c) for c in cmd], text=True, capture_output=True)
    try:
        out = json.loads(r.stdout)
    except ValueError:
        out = r.stdout[-2000:]
    return {"cmd": " ".join(str(c) for c in cmd), "rc": r.returncode, "ok": r.returncode in ok, "seconds": round(time.time() - t, 1),
            "peak_rss_mb_of_children_so_far": max(before, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss) // 1024,
            **({"stderr": r.stderr[-1500:]} if r.returncode not in ok else {})}, out


def schema_version(path):
    c = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    try:
        return c.execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone()[0]
    finally:
        c.close()


def copy(src, dst):
    c = sqlite3.connect(f"file:{src}?mode=ro", uri=True)
    c.execute("VACUUM INTO ?", (str(dst),))
    c.close()


def remove_db(path):
    for f in (pathlib.Path(path), pathlib.Path(str(path) + "-wal"), pathlib.Path(str(path) + "-shm")):
        if f.exists():
            f.unlink()


def content_digest(path):
    """sha256 over every table's rows (in key order) and the schema: the content of the file, not its bytes"""
    c = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    h = hashlib.sha256()
    for typ, name, sql in c.execute("SELECT type, name, sql FROM sqlite_master WHERE name NOT LIKE 'sqlite_%' ORDER BY type, name").fetchall():
        h.update(repr((typ, name, sql)).encode())
        if typ != "table":
            continue
        n = len(c.execute(f"SELECT * FROM {name} LIMIT 0").description)
        for row in c.execute(f"SELECT * FROM {name} ORDER BY " + ", ".join(str(i + 1) for i in range(n))):
            h.update(repr(row).encode())
    c.close()
    return h.hexdigest()


def pragma_checks(path):
    c = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    out = {"quick_check": c.execute("PRAGMA quick_check").fetchone()[0], "foreign_key_check": c.execute("PRAGMA foreign_key_check").fetchall()[:5],
           "schema_version": c.execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone()[0]}
    c.close()
    out["ok"] = out["quick_check"] == "ok" and not out["foreign_key_check"] and out["schema_version"] == "8"
    return out


def brief(name, out):
    """the part of a command's output that the report keeps"""
    if not isinstance(out, dict):
        return out
    if name == "same-characters":
        return {k: out.get(k) for k in ("ok", "schema_version", "counts", "verdicts", "vectors_with_several_voas", "vectors_with_several_rows",
                                        "pending_constructions", "identities") if k in out} | {
            "problems": out["problems"][:20] if isinstance(out.get("problems"), list) else out.get("problems")}
    if name == "names":
        return {k: (v if k != "failures" else {a: len(b) for a, b in v.items()}) for k, v in out.items()}
    if name == "groups":
        return {k: (v if k != "failures" else {a: len(b) for a, b in v.items()}) for k, v in out.items() if k not in ("not_computed_list", "list")}
    if name == "twice":
        return {k: out.get(k) for k in ("to_merge", "mergeable", "schema_version")}
    if name == "compare":
        return {k: out.get(k) for k in ("ok", "unexplained", "explained", "tables_compared", "rows_compared", "beyond_schema7", "archive")}
    if name == "migrate":
        return {k: v for k, v in out.items() if k not in ("rows_now_further_constructions", "from_archive", "relations")} | {
            "relations": len(out.get("relations", {}).get("vectors", [])) if isinstance(out.get("relations"), dict) else out.get("relations")}
    return out


def after_checks(rcft, archive, before_copy, report, tag=""):
    steps = report["steps"]
    steps.append({"step": "quick_check and foreign_key_check", "cmd": "PRAGMA quick_check; PRAGMA foreign_key_check", **pragma_checks(rcft)})
    checks = [("same-characters", [VOA_ADMIN, "rcft", "same-characters", "--rcft", rcft]),
              ("names", [VOA_ADMIN, "rcft", "names", "--rcft", rcft]),
              ("groups", [VOA_ADMIN, "rcft", "groups", "--rcft", rcft]),
              ("twice", [VOA_ADMIN, "rcft", "twice", "--rcft", rcft]),
              ("counts", [VOA_ADMIN, "rcft", "counts", "--rcft", rcft])]
    if report.get("candidates"):  # the counts of the spaces against their candidate sets: untouched by the migration
        checks.append(("space-counts", [sys.executable, ROOT / "scripts" / "set-space-counts.py", "--rcft", rcft, "--check",
                                        "--candidates", report["candidates"]]))
    else:
        steps.append({"step": "space-counts" + tag, "ok": True, "skipped": "no candidates.db next to rcft.db (--candidates)"})
    for name, cmd in checks:
        st, out = run(*cmd)
        if name == "twice" and isinstance(out, dict) and out.get("to_merge"):
            st["ok"] = False
        steps.append(dict(st, step=name + tag, result=brief(name, out) if name != "space-counts" else (out if not isinstance(out, dict) else
                                                                                                    {k: (v if not isinstance(v, list) else len(v)) for k, v in out.items()})))
        if name == "counts":
            report["counts"] = out
    if before_copy:
        st, out = run(sys.executable, ROOT / "scripts" / "compare-schema7-8.py", "--schema7", before_copy, "--schema8", rcft, "--archive", archive)
        steps.append(dict(st, step="nothing lost" + tag, result=brief("compare", out)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--rcft", default="db/rcft.db")
    ap.add_argument("--archive", default="db/archive.db")
    ap.add_argument("--candidates", default=None, help="candidates.db for set-space-counts.py --check (default: next to rcft.db)")
    ap.add_argument("--rehearse", default=None, metavar="DIR")
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--now", default=None, help="the time written as retired_at and updated_at (default: now)")
    ap.add_argument("--decisions", default=None, help="the recorded decisions on vectors with several VOAs (default: the file built "
                                                      "into voa-admin, data/voa/same-characters.json)")
    ap.add_argument("--no-backup", action="store_true", help="with --apply: no copy in <db dir>/backups/ (a temporary copy serves "
                                                             "the comparison and is removed when every step passed)")
    ap.add_argument("--keep", action="store_true", help="with --rehearse: keep the second migrated copy too")
    args = ap.parse_args()
    if args.rehearse and args.apply:
        sys.exit("--rehearse and --apply exclude each other")
    if os.environ.get("VOA_IDENTITIES"):
        # the migration groups the rows by the identities and writes the table into the database as the proven ones: a
        # trial table of the environment is never taken (voa-admin rcft migrate-voas refuses it too)
        sys.exit(f"VOA_IDENTITIES={os.environ['VOA_IDENTITIES']} is set: the migration takes the identity table built into "
                 "voa-admin only (unset the variable)")
    for path in (args.rcft, args.archive):
        if not pathlib.Path(path).exists():
            sys.exit(f"{path} does not exist")
    now = args.now or dt.datetime.now().isoformat(timespec="seconds")
    ts = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    cand = args.candidates or str(pathlib.Path(args.rcft).resolve().parent / "candidates.db")
    report = {"started": dt.datetime.now().isoformat(timespec="seconds"), "mode": "rehearse" if args.rehearse else "apply" if args.apply else "checks only",
              "rcft": args.rcft, "archive": args.archive, "now": now, "candidates": cand if pathlib.Path(cand).exists() else None, "steps": []}
    steps = report["steps"]
    migrate = lambda rcft, archive, rep: run(VOA_ADMIN, "rcft", "migrate-voas", "--rcft", rcft, "--archive", archive, "--now", now, "--report", rep,
                                             *(["--decisions", args.decisions] if args.decisions else []))
    temporary_copy = None

    if args.rehearse:
        d = pathlib.Path(args.rehearse)
        d.mkdir(parents=True, exist_ok=True)
        r7, r8, r8b, a = d / "rcft-schema7.db", d / "rcft-schema8.db", d / "rcft-schema8-second.db", d / "archive.db"
        for f in (r7, r8, r8b, a):
            if f.exists():
                sys.exit(f"{f} exists: a rehearsal starts from fresh copies (remove it, or name another directory)")
        copy(args.rcft, r7)
        copy(args.archive, a)
        report["copies"] = {"rcft_schema7": str(r7), "archive": str(a), "rcft_schema8": str(r8)}
        rcft, archive, before_copy = str(r8), str(a), str(r7)
        have = schema_version(r7)
        if have == "7":
            copy(r7, r8)
    else:
        rcft, archive, before_copy = args.rcft, args.archive, None
        have = schema_version(rcft)
    report["schema_before"] = have

    if have == "8":
        report["note"] = "already at schema 8: the checks only, nothing written"
        if args.rehearse:
            copy(r7, r8)
        after_checks(rcft, archive, None, report)
    elif have != "7":
        sys.exit(f"{args.rcft} is at schema {have}: 7 is wanted")
    else:
        src = before_copy or rcft
        st, out = run(VOA_ADMIN, "rcft", "same-characters", "--rcft", src, *(["--decisions", args.decisions] if args.decisions else []))
        steps.append(dict(st, step="before: same-characters", result=brief("same-characters", out)))
        if not all(s["ok"] for s in steps):
            report["note"] = "the checks before failed: nothing is migrated"
        elif not (args.rehearse or args.apply):
            report["note"] = "checks only: --rehearse DIR or --apply migrates"
        else:
            if args.apply:
                # the schema-7 file as it was, before the one write of this script: the comparison reads it, and it is
                # the way back if a step after the migration fails
                if args.no_backup:
                    before_copy = str(pathlib.Path(rcft).resolve().parent / f".rcft-pre-schema8-{ts}.db")
                    temporary_copy = before_copy
                else:
                    bdir = pathlib.Path(rcft).resolve().parent / "backups"
                    bdir.mkdir(parents=True, exist_ok=True)
                    before_copy = str(bdir / f"rcft-pre-schema8-{ts}.db")
                copy(rcft, before_copy)
                report["copies"] = {"rcft_schema7": before_copy}
            if args.rehearse:  # the migration's own reports: beside the copy, or with the merge reports of the database
                rep_path = lambda tag: str(pathlib.Path(rcft).with_suffix(f".migrate-schema8{tag}.json"))
            else:
                mr = pathlib.Path(rcft).resolve().parent / "merge-reports"
                mr.mkdir(parents=True, exist_ok=True)
                rep_path = lambda tag: str(mr / f"{ts}-schema8-migrate{tag}.json")
            st, out = migrate(rcft, archive, rep_path(""))
            st["ok"] = st["ok"] and isinstance(out, dict) and out.get("migrated") is True and not out.get("problems")
            steps.append(dict(st, step="migrate", result=brief("migrate", out)))
            if st["ok"]:
                after_checks(rcft, archive, before_copy, report)
                st, out = migrate(rcft, archive, rep_path("-again"))
                digest = content_digest(rcft)
                st["ok"] = st["ok"] and isinstance(out, dict) and out.get("migrated") is False
                steps.append(dict(st, step="migrate again: nothing written", result=out, content_sha256=digest))
                if args.rehearse:  # the same migration of the same copy, a second time: the same content
                    copy(r7, r8b)
                    st, out = migrate(str(r8b), archive, str(d / "migrate-second.json"))
                    second = content_digest(r8b)
                    st["ok"] = st["ok"] and second == digest
                    steps.append(dict(st, step="migrate the schema-7 copy a second time: the same content", content_sha256=second,
                                      first_content_sha256=digest))
                    if not args.keep:
                        remove_db(r8b)
    report["finished"] = dt.datetime.now().isoformat(timespec="seconds")
    report["peak_rss_mb_of_any_child"] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss // 1024
    report["ok"] = all(s.get("ok") for s in steps) and bool(steps)
    if temporary_copy:
        if report["ok"]:
            remove_db(temporary_copy)
            report["copies"]["rcft_schema7"] = None
            report["copies"]["note"] = "--no-backup: the temporary schema-7 copy was removed after every step passed"
        else:
            report["copies"]["note"] = "--no-backup, and a step failed: the schema-7 copy is kept (the way back)"
    out_dir = pathlib.Path(args.rehearse) if args.rehearse else pathlib.Path(args.rcft).resolve().parent / "merge-reports"
    if args.rehearse or args.apply:
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / ("schema8-report.json" if args.rehearse else f"{ts}-schema8.json")).write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1))
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
