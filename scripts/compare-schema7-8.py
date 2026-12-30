#!/usr/bin/env python3
"""Nothing lost: rebuild the tables of rcft.db 7 from an rcft.db 8 and compare them row by row with the schema-7 file.

    compare-schema7-8.py --schema7 rcft-before.db --schema8 rcft.db [--archive archive.db] [--out report.json]

Reads only (both files are opened read-only). From the schema-8 file it rebuilds, in memory:
  voa              one row per construction that was a row of schema 7: the defining construction of every VOA (with the
                   VOA's label and reference) and the constructions whose label the migration retired (retired_label,
                   reason "schema 8: ...": with that label and the construction's own reference); id = the
                   construction's id, content_key, name, name_tex, family, construction = spec, c = the VOA's
  voa_realization  the realizations of those constructions (voa_id = the construction's id)
  retired_label    the rows without those the migration added
and compares each with the schema-7 table, and every other table of schema 7 with the table of the same name, row by
row. Every difference is listed; one is *explained* only if it is of a kind named here:
  meta.schema_version 7 -> 8 and meta.updated_at (the migration);
  retired_label.replaced_by re-pointed from a row that is now a further construction to the VOA it belongs to
  (replaced_by always names a live VOA);
  retired_label.replaced_by taken away, with a note added to the reason, from the label of a row that was retired as
  stored twice and whose construction is a pending construction now (nothing records that it is the VOA the label
  named; the construction must be a row of pending_construction and of no VOA);
  a sentence "Also described as: X." removed from voa.reference because a construction row of the VOA is named X
  (the row is compared after putting the sentence back, and listed).
What schema 8 holds beyond schema 7 is listed too: the constructions that came back from archive.db, the pending
constructions, the labels retired by the migration, relations, invariants, identities. With --archive, each of them is
looked up in archive.db (provenance, kind 'construction'), and each archived construction must be a row of
`construction` or of `pending_construction`.
Exit 0 when there is no unexplained difference, else 1. The report is JSON (stdout, and --out).
"""
import argparse
import json
import sqlite3
import sys

MAX_LISTED = 50


def ro(path):
    return sqlite3.connect(f"file:{path}?mode=ro", uri=True)


def tables(con):
    return [n for (n,) in con.execute("SELECT name FROM sqlite_master WHERE type = 'table' AND name NOT LIKE 'sqlite_%' ORDER BY name")]


def columns(con, table):
    return [r[1] for r in con.execute(f"PRAGMA table_info({table})")]


def key_columns(con, table):
    pk = sorted((r[5], r[1]) for r in con.execute(f"PRAGMA table_info({table})") if r[5])
    return [c for _, c in pk]


def compare_rows(name, cols, old_rows, new_rows, key_idx, out, explain=None):
    """old_rows / new_rows: iterables of tuples in the same order of columns, both sorted by the key columns"""
    entry = {"columns": cols, "rows_schema7": 0, "rows_rebuilt": 0, "equal": True, "differences": [], "explained": [], "n_differences": 0}
    key = (lambda r: tuple(r[i] for i in key_idx)) if key_idx else (lambda r: r)
    it_o, it_n = iter(old_rows), iter(new_rows)
    o, n = next(it_o, None), next(it_n, None)

    def diff(kind, a, b):
        e = {"kind": kind, **({"schema7": list(a)} if a is not None else {}), **({"rebuilt": list(b)} if b is not None else {})}
        why = explain(kind, a, b) if explain else None
        if why:
            if len(entry["explained"]) < MAX_LISTED:
                entry["explained"].append(dict(e, why=why))
            entry["n_explained"] = entry.get("n_explained", 0) + 1
            return
        entry["equal"] = False
        entry["n_differences"] += 1
        if len(entry["differences"]) < MAX_LISTED:
            entry["differences"].append(e)

    order = lambda k: tuple((x is not None, x) for x in k)  # NULL first, as SQLite sorts
    while o is not None or n is not None:
        if o is not None:
            entry["rows_schema7"] += 1 if n is None or order(key(o)) <= order(key(n)) else 0
        if n is not None:
            entry["rows_rebuilt"] += 1 if o is None or order(key(n)) <= order(key(o)) else 0
        if n is None or (o is not None and order(key(o)) < order(key(n))):
            diff("only in schema 7", o, None)
            o = next(it_o, None)
        elif o is None or order(key(n)) < order(key(o)):
            diff("only in schema 8", None, n)
            n = next(it_n, None)
        else:
            if o != n:
                diff("changed", o, n)
            o, n = next(it_o, None), next(it_n, None)
    out[name] = entry
    return entry["equal"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--schema7", required=True)
    ap.add_argument("--schema8", required=True)
    ap.add_argument("--archive", default=None)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    c7, c8 = ro(args.schema7), ro(args.schema8)
    v7 = c7.execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone()[0]
    v8 = c8.execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone()[0]
    if (v7, v8) != ("7", "8"):
        sys.exit(f"--schema7 is at schema {v7} and --schema8 at {v8}: 7 and 8 are wanted")
    report = {"schema7": args.schema7, "schema8": args.schema8, "tables": {}, "unexplained": []}
    T = report["tables"]

    # ---- voa: the constructions that were rows of schema 7
    migrated = {k: (l, r) for l, k, r in c8.execute("SELECT label, content_key, replaced_by FROM retired_label "
                                                    "WHERE kind = 'voa' AND reason LIKE 'schema 8:%'")}
    rebuilt = []
    for cid, key, name, tex, fam, spec, cref, how, vlabel, vc, vref in c8.execute(
            "SELECT c.id, c.content_key, c.name, c.name_tex, c.family, c.spec, c.reference, c.how, v.label, v.c, v.reference "
            "FROM construction c JOIN voa v ON v.id = c.voa_id ORDER BY c.id"):
        if how == "defining":
            rebuilt.append((cid, vlabel, key, name, tex, vc, fam, spec, vref))
        elif key in migrated:
            rebuilt.append((cid, migrated[key][0], key, name, tex, vc, fam, spec, cref))
    cols = ["id", "label", "content_key", "name", "name_tex", "c", "family", "construction", "reference"]
    old = c7.execute("SELECT " + ", ".join(cols) + " FROM voa ORDER BY id").fetchall()

    def reference_sentence(kind, a, b):
        # "Also described as: X." removed from the reference because a construction of the VOA is named X
        if kind != "changed" or a[:8] != b[:8] or not a[8]:
            return None
        gone = [s for s in a[8].replace(". ", ".\n").split("\n") if s.startswith("Also described as: ")]
        names = {n for (n,) in c8.execute("SELECT c2.name FROM construction c1 JOIN construction c2 ON c2.voa_id = c1.voa_id WHERE c1.id = ?", (a[0],))}
        rest = a[8]
        for s in gone:
            if s[len("Also described as: "):].rstrip(".") in names:
                rest = rest.replace(s, "").replace("  ", " ").strip()
        if (rest or None) == b[8]:
            return "the sentence 'Also described as: X.' is said by a construction row of the VOA named X"
        return None

    compare_rows("voa", cols, old, rebuilt, [0], T, reference_sentence)
    ids7 = {r[0] for r in rebuilt}

    # ---- voa_realization
    cols = ["voa_id", "vector_id", "row_map"]
    new = [r for r in c8.execute("SELECT construction_id, vector_id, row_map FROM realization ORDER BY 1, 2") if r[0] in ids7]
    compare_rows("voa_realization", cols, c7.execute("SELECT voa_id, vector_id, row_map FROM voa_realization ORDER BY 1, 2").fetchall(), new, [0, 1], T)

    # ---- retired_label
    cols = ["label", "kind", "replaced_by", "content_key", "reason", "retired_at"]
    now_live = {l: r for l, r in migrated.values()}  # a label the migration retired -> the VOA it is a construction of

    def repointed(kind, a, b):
        # replaced_by always names a live VOA: where it named a row that is now a further construction, it names that VOA
        if kind == "changed" and a[:2] + a[3:] == b[:2] + b[3:] and now_live.get(a[2]) == b[2]:
            return f"replaced_by re-pointed: {a[2]} is now a construction of the VOA {b[2]}"
        # the label of a row retired as stored twice whose construction is pending now: nothing says which VOA it is
        mark = " [schema 8: its construction "
        if (kind == "changed" and a[:2] == b[:2] and a[3] == b[3] and a[5] == b[5] and a[2] is not None and b[2] is None
                and b[4].startswith(a[4] + mark) and b[3] in pending_keys and b[3] not in stored_keys):
            return f"replaced_by taken away: the construction of {a[0]} is pending, and nothing records that it is {a[2]}"
        return None

    pending_keys = {k for (k,) in c8.execute("SELECT content_key FROM pending_construction")}
    stored_keys = {k for (k,) in c8.execute("SELECT content_key FROM construction")}

    compare_rows("retired_label", cols, c7.execute("SELECT " + ", ".join(cols) + " FROM retired_label ORDER BY label").fetchall(),
                 c8.execute("SELECT " + ", ".join(cols) + " FROM retired_label WHERE NOT (kind = 'voa' AND reason LIKE 'schema 8:%') ORDER BY label").fetchall(),
                 [0], T, repointed)

    # ---- every other table of schema 7
    t8 = set(tables(c8))
    for t in tables(c7):
        if t in ("voa", "voa_realization", "retired_label"):
            continue
        if t not in t8:
            T[t] = {"equal": False, "differences": [{"kind": "the table is not in schema 8"}], "n_differences": 1}
            continue
        cols = columns(c7, t)
        if cols != columns(c8, t):
            T[t] = {"equal": False, "differences": [{"kind": "columns differ", "schema7": cols, "rebuilt": columns(c8, t)}], "n_differences": 1}
            continue
        pk = key_columns(c7, t)
        order = ", ".join(pk) if pk else ", ".join(str(i + 1) for i in range(len(cols)))
        key_idx = [cols.index(c) for c in pk] if pk else None
        explain = None
        if t == "meta":
            explain = lambda kind, a, b: ("the migration" if (kind == "changed" and a[0] in ("schema_version", "updated_at"))
                                          or (kind == "only in schema 8" and b[0] == "updated_at") else None)
        q = f"SELECT * FROM {t} ORDER BY {order}"
        compare_rows(t, cols, c7.execute(q), c8.execute(q), key_idx, T, explain)
        for k in ("differences", "explained"):
            if not T[t][k]:
                del T[t][k]
        del T[t]["columns"]
    report["tables_new_in_schema8"] = sorted(t8 - set(tables(c7)))

    # ---- what schema 8 holds beyond schema 7
    extra = c8.execute("SELECT c.id, c.content_key, c.name, c.how, v.label FROM construction c JOIN voa v ON v.id = c.voa_id ORDER BY c.id").fetchall()
    extra = [r for r in extra if r[0] not in ids7]
    pending = c8.execute("SELECT content_key, name, source FROM pending_construction ORDER BY content_key").fetchall()
    report["beyond_schema7"] = {
        "constructions_not_rows_of_schema7": len(extra),
        "by_how": dict(sorted({h: sum(1 for r in extra if r[3] == h) for h in {r[3] for r in extra}}.items())),
        "pending_constructions": len(pending),
        "labels_retired_by_the_migration": sorted(l for l, _ in migrated.values()),
        "relations": c8.execute("SELECT COUNT(*) FROM vector_relation").fetchone()[0],
        "relation_members": c8.execute("SELECT COUNT(*) FROM vector_relation_member").fetchone()[0],
        "invariants": c8.execute("SELECT COUNT(*) FROM voa_invariant").fetchone()[0],
        "identities": c8.execute("SELECT COUNT(*) FROM identity").fetchone()[0],
        "voas": c8.execute("SELECT COUNT(*) FROM voa").fetchone()[0],
        "constructions": c8.execute("SELECT COUNT(*) FROM construction").fetchone()[0]}
    if args.archive:
        ar = ro(args.archive)
        archived = {}
        for key, method, n in ar.execute("SELECT content_key, method, COUNT(*) FROM provenance WHERE object_kind = 'construction' GROUP BY 1, 2"):
            archived.setdefault(key, []).append(method)
        stored = {r[1] for r in extra}
        pend = {r[0] for r in pending}
        all_keys = {k for (k,) in c8.execute("SELECT content_key FROM construction")}
        not_from_archive = sorted(stored - set(archived))
        lost = sorted(k for k in archived if k not in all_keys and k not in pend)
        pending_not_archived = sorted(pend - set(archived))
        report["archive"] = {"path": args.archive, "constructions_archived": len(archived),
                             "by_method": {m: sum(1 for v in archived.values() if m in v) for m in sorted({m for v in archived.values() for m in v})},
                             "back_as_constructions": len(stored & set(archived)), "back_as_pending": len(pend & set(archived)),
                             "archived_and_a_row_of_schema7_already": len([k for k in archived if k in all_keys and k not in stored]),
                             "constructions_not_from_the_archive": not_from_archive, "pending_not_from_the_archive": pending_not_archived,
                             "archived_and_nowhere_in_schema8": lost}
        for name, xs in (("a construction beyond schema 7 that is not in the archive", not_from_archive),
                         ("a pending construction that is not in the archive", pending_not_archived),
                         ("an archived construction that is nowhere in schema 8", lost)):
            if xs:
                report["unexplained"].append({"problem": name, "n": len(xs), "first": xs[:5]})
    for t, e in T.items():
        if not e["equal"]:
            report["unexplained"].append({"table": t, "n": e["n_differences"]})
    report["explained"] = {t: e.get("n_explained", 0) for t, e in T.items() if e.get("n_explained")}
    report["tables_compared"] = len(T)
    report["rows_compared"] = sum(e.get("rows_schema7", 0) for e in T.values())
    report["ok"] = not report["unexplained"]
    T["voa"].pop("columns", None), T["voa_realization"].pop("columns", None), T["retired_label"].pop("columns", None)
    text = json.dumps(report, indent=1)
    if args.out:
        open(args.out, "w").write(text + "\n")
    print(text)
    return 0 if report["ok"] else 1


if __name__ == "__main__":
    sys.exit(main())
