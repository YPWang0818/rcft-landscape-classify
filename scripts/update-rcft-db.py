#!/usr/bin/env python3
"""Merge finished, fully analysed results of the pipeline into rcft.db, candidates.db and archive.db.

    scripts/update-rcft-db.py --snapshot FILE ... [--seed-plan FILE ...] [--allow-delete] [--dry-run] [--no-backup]
        [--rcft db/rcft.db] [--archive db/archive.db] [--candidates <next to rcft.db>] [--catalogue db/catalogue/current.db]
        [--mtc db/mtc.json] [--host local] [--skip-target ATLAS_ID@C ...] [--skip-file FILE ...] [--plan-tag TAG]
        [--decisions FILE] [--accept-on-occupied --reason TEXT]
        [--charlib-cache db/charlib-cache] [--check-jobs N] [--reuse-plan]
    scripts/update-rcft-db.py --rename-voas [--dry-run]       # every construction's name and whole group from its spec
    scripts/update-rcft-db.py --exotic-references [--dry-run] # the reference of every VOA of kind exotic from its entry
    scripts/update-rcft-db.py --merge-stored-twice [--dry-run] [--also KEEP=MERGE ... --reason TEXT]
                                                              # VOAs of one vector that are one VOA become one
    scripts/update-rcft-db.py --record-decisions [--decisions FILE] [--dry-run]
                                                              # the record into the tables; pending constructions placed
    scripts/update-rcft-db.py --primary VOA=KEY ... [--dry-run]   # the primary (shown) construction of a VOA

A snapshot is a consistent copy of a bootstrap_data.db (scripts/snapshot-db.py). In order:
1. rcft.db is created if missing; `voa-admin rcft import-mtc` adds every datum of db/mtc.json not yet present
   (append-only labels; idempotent). archive.db and candidates.db are created if missing. A new rcft.db gets the
   proven identities built into voa-admin (`voa-admin rcft identities --record`).
2. `voa-admin rcft check` turns each snapshot into a merge plan (exact: Xi P re-verified, identifications rebuilt
   with row maps, the Xi certificate, the soundness check against catalogue.db); plans are kept next to the snapshot.
3. Checks here: a space merges only if its plan says `mergeable`; every mergeable result of one space (another
   snapshot, another method) must agree on Lambda, chi and the consistent vector set, else it is a conflict (archive.db,
   never merged); the results of one space that agree are merged as ONE result with every construction any of them
   gives for a vector (combine_results: a different construction from another result is placed like any other, never
   dropped); a space already in rcft.db must keep (Lambda, chi), and a vector of it missing from the new set is a
   deletion, refused without --allow-delete; the datum must be in rcft.db.
4. Unless --no-backup, a copy of rcft.db and archive.db as they were (<db dir>/backups/*-pre-merge-<ts>.db, the newest 5
   kept). Then the writes, in this order: rcft.db in one transaction that stays open (spaces, vectors, VOAs,
   constructions, relations, pending rows, the chains, the names; foreign_key_check); archive.db (conflicts, Xi
   certificates, excluded sets); candidates.db (the candidate sets); rcft.db again (the counts of the candidate sets)
   and its COMMIT; archive.db (provenance, the merge log with every row this merge removed in full). Whatever a rule of
   rcft.db refuses is refused before archive.db and candidates.db are written: a refused merge leaves the three files
   as they were.
--skip-target leaves the results of those targets out of the plans (they stay in bootstrap_data.db, unmerged); with
--skip-file and --plan-tag a large snapshot is merged in pieces (the whole plan is held in memory).
Candidates: the candidates of a space are a block set in candidates.db (`voa-admin blocks`), with its viable set an
alias of it; rcft.db keeps rows (labels, realizations) only for identified and classified vectors, numbered after
character_space.label_high. Every consistent vector of a merged result is a candidate: the set grows by union, and with
--allow-delete it becomes the result's set. Excluded vectors become one excluded set per (space, test, result) in
archive.db. One vector per orbit of Aut(datum): plans carry only orbit representatives (the smallest a), with orbit_size.
Counted spaces: a result with more vectors than the scan stages' limit (max_result_vectors, 200,000) is parked and not
analysed; a snapshot made with scripts/snapshot-db.py --without-parked leaves its vectors out and lists it in meta
'omitted_vectors'. Such a result merges as a space with completeness `counted` and candidate_count = its number of
candidates (state 'pending', see scripts/set-space-counts.py), without vectors and exclusions. It never deletes or
replaces a vector of the space; a partial (seeded) space becomes counted, a counted space becomes bootstrap when its
analysed result merges later.
VOAs and constructions (rcft.db schema 8). A row of `voa` is one VOA; its constructions are rows of `construction` (a
VOA has ANY number of them), each with how it is known to be that VOA (`how`: defining | construction | identity |
theorem | decision, with the identities or the reason); a character vector carries ANY number of VOAs, and a VOA has
exactly ONE vector. This script needs schema 8: a schema-7 rcft.db is refused (scripts/migrate-schema8.py migrates it;
never a merge and never a dry run).
What the merge does with a construction of a plan on a vector is one function (landing), used by the trial pass, by
"does this space change" and by the write:
  - the construction is stored (by content key) and realizes the vector: nothing;
  - it is stored and its VOA has another vector: blocked (a VOA has exactly one character vector);
  - the vector carries no VOA: a new VOA (label V<c>.<n> after the largest, live or retired), its defining
    construction and the realization;
  - the vector carries VOAs: `voa-admin rcft decide` says what is KNOWN, and nothing is decided by the characters:
      one VOA with a VOA of the vector by construction (one construction form), by a proven identity (the identities
      of the database's tables), or by a record (theorem, decision) -> a further construction of that VOA, with `how`,
      the construction of that VOA it is linked to (`same_as`), its identities or reason, and its row map
      ("further_constructions" in the report);
      recorded as different from every VOA of the vector -> a new VOA, with the relation (`vector_relation`, over all
      the VOAs it names; a relation over a subset that it implies is replaced) and the invariants (`voa_invariant`);
      anything else -> a row of `pending_construction` (once; no VOA, not dropped, not called the same VOA), listed in
      "occupied_vectors.pending" with what a person needs. --accept-on-occupied --reason TEXT stores such a
      construction as a new VOA without a relation: `voa-admin rcft same-characters` then fails on the vector.
The record of decisions is data/voa/same-characters.json built into voa-admin (--decisions FILE for another); the
proven identities are the tables `identity` / `identity_side` of rcft.db (written from data/voa/identities.json by
`voa-admin rcft identities --record`). --record-decisions brings the tables in line with the record and the
identities after they changed, for EVERY vector with several VOAs (with or without an entry in the record): relations
and invariants the tables lack, VOAs of a vector that the record, a construction form or an identity calls one VOA
(merged), every pending construction asked again (placed when something now says what it is), and the chain of every
VOA computed again. An invariant that the tables hold with another value is a conflict: nothing of that vector is
written and the exit code is 1 (a record that corrects a value names it: "v1_replaces").
--merge-stored-twice merges the VOAs of one vector that are one VOA by construction or by a proven identity
(`voa-admin rcft twice` has the proof: for each VOA that goes, the link between ONE of its constructions and one of
the VOA it joins): the VOA with the smallest id keeps its label, the constructions of the others become its
constructions, their labels are retired with replaced_by; nothing is lost, and the transaction is rolled back unless
every construction and realization is as before. --also KEEP=MERGE --reason TEXT does the same for two VOAs a
person calls one (how = 'decision'; the reason is stored for these pairs and for nothing else); VOAs that a relation
calls different are never merged, and a set that nothing links is not merged (an empty `how` is no decision).
What every construction of a VOA says (`how`, `same_as`, `reason`, its identities) is the chain of the VOA
(`voa-admin rcft chain` is the rule, this script only asks it): a statement about that construction and the one it
names. It is computed again whenever a VOA gets a construction or VOAs are merged; every row that changes is in the
report with what it said ("restated"), and a recorded theorem or decision that no row holds any more in full
("links_dropped", and merge_log.deleted of archive.db).
Nothing is removed or replaced without a record: a pending row goes only where its construction is placed
("pending_placed"; a construction pending on another vector blocks), a replaced relation, a corrected invariant, the
row of a merged VOA and every row of a deleted vector are in the report in full and in archive.db. --primary VOA=KEY
changes which construction of a VOA is shown (voa.primary_construction: one UPDATE and the name pass; the label and
the defining construction stay).
A vector deleted with --allow-delete leaves its VOAs without a vector: they are NOT deleted, the report names them
("deleted.voas_left_without_vector") and the check fails on them until a person decides; the realizations (with their
row maps), relations (with their evidence) and pending rows of the vector are in "deleted.rows_of_deleted_vectors".
The other groups of an identification (several groups of constructions match one vector) are not stored and not
pending: "other_groups" in the report counts them, lists the first, counts what it leaves out and names the file
with all of them (<db dir>/merge-reports/<ts>-other-groups.json).
VOA names: after every write, the name, TeX form, family and whole current group (`current_group`) of every
construction are computed again from its spec (`voa-admin charlib names --rcft`, the one naming function); the
discriminators depend on the whole table, so a new construction can add one to an older name. A VOA shows the name of
its primary construction (view voa_shown). --rename-voas does only that pass.
After every merge the report carries `voa-admin rcft same-characters` (the check of schema 8) and `rcft counts`: the
three counts (vectors with a VOA, VOAs, constructions), which are three different numbers.
Labels are append-only: a VOA merged into another leaves its label in retired_label with replaced_by (always a live
VOA: a foreign key), a deleted vector leaves its label in retired_range, and new rows are numbered after the largest
label, live or retired.
Everything is keyed by content: merging the same snapshot again changes nothing (rcft.db stays byte-identical). The
report (JSON) is printed and written to <db dir>/merge-reports/<ts>.json.
"""
from __future__ import annotations

import argparse
import datetime as dt
import fcntl
import fractions
import json
import os
import pathlib
import re
import shutil
import sqlite3
import hashlib
import subprocess
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parents[1]
VOA_ADMIN = pathlib.Path(os.environ.get("VOA_ADMIN") or shutil.which("voa-admin") or ROOT / "build" / "release" / "bin" / "voa-admin")


def dumps(x):
    return json.dumps(x, separators=(",", ":"))


def canonical(x):
    return json.dumps(x, separators=(",", ":"), sort_keys=True)


def vector_key(space_key, a):
    """content key of a vector: sha256 of "<space key>|<a as compact JSON>" (voa-admin rcft check)"""
    return hashlib.sha256(f"{space_key}|{dumps(a)}".encode()).hexdigest()


class Store:
    """Every candidate of a space is a point of its block set in candidates.db (population 'candidates'); rcft.db keeps
    rows only for identified and classified vectors. Reads and writes go through voa-admin blocks."""

    def __init__(self, path):
        self.path = str(path)
        self.cache = {}

    def info(self, space_key):
        """(source, orbits, one_by_one, d) of the space's candidate set, or None"""
        c = sqlite3.connect(f"file:{self.path}?mode=ro", uri=True)
        try:
            return c.execute("SELECT source, orbits, one_by_one, d FROM cand_set WHERE space_key = ? AND population = 'candidates'",
                             (space_key,)).fetchone()
        finally:
            c.close()

    def viable_orbits(self, space_key):
        """orbits of the space's viable set (an alias counts as the candidate set), or None"""
        c = sqlite3.connect(f"file:{self.path}?mode=ro", uri=True)
        try:
            row = c.execute("SELECT orbits, same_as FROM cand_set WHERE space_key = ? AND population = 'viable'", (space_key,)).fetchone()
            if row and row[1]:
                row = c.execute("SELECT orbits, NULL FROM cand_set WHERE space_key = ? AND population = ?", (space_key, row[1])).fetchone()
            return row[0] if row else None
        finally:
            c.close()

    def points(self, space_key):
        """the candidate points of the space (a lists), [] without a set"""
        if space_key not in self.cache:
            inf = self.info(space_key)
            if inf is None:
                self.cache[space_key] = []
            elif inf[3] == 0:
                self.cache[space_key] = [[] for _ in range(inf[1])]
            else:
                self.cache[space_key] = json.loads(admin("blocks", "dump", "--db", self.path, "--space-key", space_key,
                                                         "--n", str(inf[1] + 1)))
        return self.cache[space_key]

    def keys(self, space_key):
        """content key -> a of the space's candidates (loads every point; contains() / member_keys() do not)"""
        return {vector_key(space_key, a): a for a in self.points(space_key)}

    def contains(self, space_key, pts):
        """for each point a of pts: is it a candidate of the space? (voa-admin blocks contains: one pass, no full load)"""
        if not pts:
            return []
        if self.info(space_key) is None:
            return [False] * len(pts)
        idx = json.loads(admin("blocks", "contains", "--db", self.path, "--space-key", space_key, "--population", "candidates",
                               input=dumps(pts)))
        return [i >= 0 for i in idx]

    def member_keys(self, space_key, vectors):
        """content keys of those of the given vectors (dicts with 'a') that are candidates of the space"""
        vs = list(vectors)
        return {vector_key(space_key, v["a"]) for v, m in zip(vs, self.contains(space_key, [v["a"] for v in vs])) if m}

    def put(self, space_key, points, one_by_one, source, provenance):
        """the space's candidate set; its viable set is the same set (an alias: the pipeline applies gluing already)"""
        d = len(points[0]) if points else 0
        admin("blocks", "put-set", "--db", self.path, input=dumps({
            "space_key": space_key, "population": "candidates", "source": source, "d": d, "points": points,
            "one_by_one": one_by_one, "provenance": provenance}))
        admin("blocks", "alias", "--db", self.path, "--space-key", space_key)
        self.cache.pop(space_key, None)


def c_slug(c: str) -> str:
    q = fractions.Fraction(c)
    return str(q.numerator) if q.denominator == 1 else f"{q.numerator}o{q.denominator}"


def admin(*args, capture=True, stream_err=False, input=None):
    """stream_err: voa-admin's stderr (progress lines) goes straight to ours instead of being captured"""
    r = subprocess.run([str(VOA_ADMIN), *map(str, args)], stdout=subprocess.PIPE if capture else None,
                       stderr=None if stream_err else (subprocess.PIPE if capture else None), text=True, input=input)
    if r.returncode != 0:
        sys.exit(f"voa-admin {' '.join(map(str, args[:2]))} failed: {(r.stderr or '')[-800:]}")
    return r.stdout


def default_catalogue():
    cur = pathlib.Path("db/catalogue/current.db")
    if cur.exists():
        return cur
    cats = sorted(pathlib.Path("db/catalogue").glob("catalogue-[0-9]*.db"), key=lambda p: int(p.stem.split("-")[1]))
    return cats[-1] if cats else None


def apply_names(rc, rcft_path):
    """rcft.db 8: the name, TeX form, family and whole current group of every CONSTRUCTION from its spec, inside the
    caller's transaction: `voa-admin charlib names` over the whole table (the
    discriminators depend on it), with the identities of the database. A VOA shows the name of its primary construction
    (the view voa_shown), so nothing is written to `voa`. A pending construction is named among the constructions of
    its vector, stored and pending. Returns a report; "voa" in an entry is the label of the construction's VOA."""
    rows = rc.execute("SELECT c.id, v.label, c.name, c.name_tex, c.family, c.current_group, c.spec, c.content_key, "
                      "c.id = v.primary_construction FROM construction c JOIN voa v ON v.id = c.voa_id ORDER BY c.id").fetchall()
    cmd = ["charlib", "names", "--rcft", rcft_path]
    out = json.loads(admin(*cmd, input=json.dumps([{"key": r[0], "spec": json.loads(r[6])} for r in rows])))
    renamed, described, groups_set, by_id = [], [], 0, {}
    for r, x in zip(rows, out["names"]):
        cid, label, name, tex, fam, grp, _, key, primary = r
        assert x["key"] == cid
        by_id[cid] = (label, x["name"])
        if not x["family"]:  # the table's CHECK would refuse it: stop before writing anything wrong
            raise RuntimeError(f"{label} (construction {key[:12]}): the naming code gives no family ({x['error']})")
        if x["name_tex"] is None:
            described.append({"voa": label, "construction": key, "name": x["name"], "error": x["error"]})
        if (name, tex, fam, grp) != (x["name"], x["name_tex"], x["family"], x["current_group"]):
            rc.execute("UPDATE construction SET name = ?, name_tex = ?, family = ?, current_group = ? WHERE id = ?",
                       (x["name"], x["name_tex"], x["family"], x["current_group"], cid))
            if (name, tex, fam) != (x["name"], x["name_tex"], x["family"]):
                e = {"voa": label, "from": name, "to": x["name"]} if name != x["name"] else {"voa": label, "name": name}
                renamed.append(dict(e, construction=key, primary=bool(primary)))
            else:
                groups_set += 1
    # a name that constructions of DIFFERENT VOAs still share (constructions of one VOA may share a name: the same
    # construction under two specs)
    shared = []
    for g in out["unresolved"]:
        labels = sorted({by_id[k][0] for k in g})
        if len(labels) > 1:
            shared.append({"name": by_id[g[0]][1], "voas": labels})
    pend = rc.execute("SELECT content_key, vector_id, spec, name, name_tex, family FROM pending_construction ORDER BY vector_id, content_key").fetchall()
    pending_renamed = 0
    if pend:
        items = []
        for vec in sorted({p[1] for p in pend}):
            for cid, spec in rc.execute("SELECT c.id, c.spec FROM realization r JOIN construction c ON c.id = r.construction_id "
                                        "WHERE r.vector_id = ? ORDER BY c.id", (vec,)):
                items.append({"key": ["c", cid], "set": vec, "spec": json.loads(spec)})
        items += [{"key": ["p", p[0], p[1]], "set": p[1], "spec": json.loads(p[2])} for p in pend]
        old = {(p[0], p[1]): p[3:] for p in pend}
        for x in json.loads(admin(*cmd, input=json.dumps(items)))["names"]:
            if x["key"][0] != "p" or not x["family"]:
                continue
            k = (x["key"][1], x["key"][2])
            if old[k] != (x["name"], x["name_tex"], x["family"]):
                rc.execute("UPDATE pending_construction SET name = ?, name_tex = ?, family = ? WHERE content_key = ? AND vector_id = ?",
                           (x["name"], x["name_tex"], x["family"], k[0], k[1]))
                pending_renamed += 1
    return {"voas": rc.execute("SELECT COUNT(*) FROM voa").fetchone()[0], "constructions": len(rows), "renamed": renamed,
            "described": described, "shared": shared, "current_groups_set": groups_set, "pending_renamed": pending_renamed}


def schema_version(path):
    c = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    try:
        row = c.execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone()
    finally:
        c.close()
    return int(row[0]) if row else None


def ensure_dbs(args):
    if not pathlib.Path(args.archive).exists():
        admin("db", "init", "--kind", "archive", "--path", args.archive)
    if not pathlib.Path(args.candidates).exists():
        admin("blocks", "init", "--db", args.candidates)
    for path, kind in ((args.rcft, "rcft"), (args.archive, "archive")):
        if pathlib.Path(path).exists():
            want = int(re.search(r"'schema_version', '(\d+)'", (ROOT / "schema" / f"{kind}.sql").read_text()).group(1))
            have = schema_version(path)
            if kind == "rcft" and have == 7 and want == 8:
                # schema 8 makes a row of voa one VOA and its constructions rows of `construction`: a migration of its
                # own, rehearsed on copies, and never part of a merge or of a dry run
                sys.exit(f"{path} is at schema 7: this version of the code reads schema 8 (migrate it with "
                         "scripts/migrate-schema8.py --rehearse DIR, then --apply; it runs voa-admin rcft migrate-voas)")
            if have is not None and have != want:
                sys.exit(f"{path} is at schema {have}; this version of the code reads schema {want}")
    rep = json.loads(admin("rcft", "import-mtc", "--rcft", args.rcft, "--mtc", args.mtc,
                           "--report", str(pathlib.Path(args.rcft).with_suffix(".import-report.json"))))
    # rcft.db 8 holds the proven identities, and the tools read them there. A new database gets the table built into
    # voa-admin (data/voa/identities.json); one whose table differs from the built-in one is used as it is, and said
    # (after a change of the data file: voa-admin rcft identities --record)
    c = sqlite3.connect(f"file:{args.rcft}?mode=ro", uri=True)
    empty = c.execute("SELECT COUNT(*) FROM identity").fetchone()[0] == 0
    c.close()
    if empty and not args.dry_run:
        admin("rcft", "identities", "--rcft", args.rcft, "--record")
    ids = json.loads(admin("rcft", "identities", "--rcft", args.rcft))
    if not ids["equal"]:
        print(f"warning: the identities of {args.rcft} are not those built into voa-admin (only in the database: {ids['only_in_database']}; "
              f"only built in: {ids['only_built_in']}; different: {ids['different']}): the database's are used; "
              "voa-admin rcft identities --record writes the built-in ones", file=sys.stderr)
        rep["identities"] = {k: ids[k] for k in ("equal", "only_in_database", "only_built_in", "different")}
    return rep


def plan_of(snap, args):
    out = snap.with_suffix(f".plan.{args.plan_tag}.json" if args.plan_tag else ".plan.json")
    cmd = ["rcft", "check", "--snapshot", snap, "--archive", args.archive, "--depth", args.depth]
    if args.catalogue:
        cmd += ["--catalogue", args.catalogue]
    if args.skip_target:
        cmd += ["--skip-target", ",".join(args.skip_target)]
    if args.charlib_cache:
        cmd += ["--charlib-cache", args.charlib_cache]
    # what the plan depends on: the snapshot file, the checker, the catalogue, the depth and the skipped targets
    # (archive.db only decides whether a Xi certificate is recomputed). --reuse-plan takes a plan with the same key.
    st = pathlib.Path(snap).stat()
    key = {"snapshot": [str(pathlib.Path(snap).resolve()), st.st_size, int(st.st_mtime)],
           "voa_admin": hashlib.sha256(VOA_ADMIN.read_bytes()).hexdigest(), "catalogue": str(args.catalogue) if args.catalogue else None,
           "depth": str(args.depth), "skip": sorted(args.skip_target)}
    if args.reuse_plan and out.exists():
        old = json.loads(out.read_text())
        if old.get("plan_key") == key:
            print(f"plan reused: {out}", file=sys.stderr)
            return old
        print(f"plan not reused (its key differs): {out}", file=sys.stderr)
    n = max(1, args.check_jobs)
    if n == 1:
        plan = json.loads(admin(*cmd, stream_err=True))
        plan["plan_key"] = key
        out.write_text(json.dumps(plan, separators=(",", ":")) + "\n")
        return plan
    # the check in n processes (voa-admin rcft check --shard k/n deals the results by their vector counts); the parts
    # are joined in result order, so the plan equals the one of a single process
    procs = [subprocess.Popen([str(VOA_ADMIN), *map(str, cmd), "--shard", f"{k}/{n}"], stdout=subprocess.PIPE, text=True)
             for k in range(n)]
    parts = [p.communicate()[0] for p in procs]
    for k, p in enumerate(procs):
        if p.returncode != 0:
            sys.exit(f"voa-admin rcft check --shard {k}/{n} failed (exit {p.returncode})")
    parts = [json.loads(t) for t in parts]
    plan = parts[0]
    for q in parts[1:]:
        plan["results"] += q["results"]
        plan["skipped"] += q["skipped"]
    plan["results"].sort(key=lambda r: r["result_id"])
    plan["skipped"].sort(key=lambda r: r["result_id"])
    plan["plan_key"] = key
    out.write_text(json.dumps(plan, separators=(",", ":")) + "\n")
    return plan


def consistent_set(res):
    return sorted(v["content_key"] for v in res["vectors"] if v["verdict"] == "consistent")


def combine_results(items, report=None):
    """The results of one space (several snapshots, several seed plans) as ONE result to merge. A
    character vector carries any number of VOAs, so no result stands for the others: every vector of every result is
    kept, a vector's status is the highest one found, and its VOAs are ALL the constructions the results give for it
    (one per content key, in the order of the results). Each goes through the same placing as any construction
    (landing): stored, a further construction of a VOA of the vector, a new VOA by a record, or pending. Nothing is
    dropped because another result named the vector first.
    items: [(snapshot, host, plan, result)]. The first result gives the space's data and the result's own fields (the
    results of one space agree on these: checked by the caller). A VOA taken from another result carries "_from" = the
    index of its item (its host and result are its provenance). report: gets "several_results", the vectors for which
    the results give different constructions, each with the host and result of every construction."""
    first = items[0][3]
    if len(items) == 1:
        return first
    vectors, at = list(first["vectors"]), {}
    for i, v in enumerate(vectors):
        if v["verdict"] == "consistent":
            at[v["content_key"]] = i
    changed = set()
    differ = {}
    for n, (_, host, _, res) in enumerate(items[1:], start=1):
        for v in res["vectors"]:
            if v["verdict"] != "consistent":
                continue  # the excluded vectors of every result go to archive.db, result by result
            i = at.get(v["content_key"])
            if i is None:  # (seeds: the vector sets are not compared) a vector the first result does not have
                at[v["content_key"]] = len(vectors)
                w = dict(v)
                w["voas"] = [dict(x, _from=n) for x in voas_of(v)]
                w.pop("voa", None)
                vectors.append(w)
                changed.add(len(vectors) - 1)
                continue
            mine = voas_of(vectors[i])
            more = [x for x in voas_of(v) if x["content_key"] not in {y["content_key"] for y in mine}]
            up = RANK[v["status"]] > RANK[vectors[i]["status"]]
            if not more and not up:
                continue
            if i not in changed:
                vectors[i] = dict(vectors[i])
                changed.add(i)
            w = vectors[i]
            if up:
                w["status"] = v["status"]
                for k in ("ident_groups", "versions"):
                    if not mine and k in v:
                        w[k] = v[k]
            if more:
                w["voas"] = list(mine) + [dict(x, _from=n) for x in more]
                w.pop("voa", None)
                if mine:
                    differ[v["content_key"]] = i
    if report is not None:
        for key, i in sorted(differ.items()):
            report.setdefault("several_results", []).append(
                {"space_key": first["space"]["content_key"], "atlas_id": first["atlas_id"], "c": first["c"], "vector_key": key,
                 "a": vectors[i]["a"],
                 "constructions": [{"name": x["name"], "content_key": x["content_key"], "host": items[x.get("_from", 0)][1],
                                    "result_id": items[x.get("_from", 0)][3]["result_id"]} for x in voas_of(vectors[i])],
                 "note": "the results of this space give different constructions for one vector: each is placed by what is known "
                         "(a further construction of a VOA of the vector, a new VOA by a record, or pending)"})
    out = dict(first, vectors=vectors)
    # what the results say of the space as a whole: the strongest statement any of them makes (a seed plan that
    # classifies the space is not undone by one that lists a part of it)
    said = [it[3]["completeness"] for it in items if it[3].get("completeness")]
    if said:
        out["completeness"] = max(said, key=["partial", "counted", "bootstrap", "classification"].index)
    return out


LABEL_KIND = {"voa": "voa", "character_vector": "vector"}  # table -> retired_label.kind


def retire(rc, kind, label, content_key, replaced_by, reason):
    """A row leaves rcft.db: its label goes to retired_label and is never given out again. Schema 7: a vector label is
    retired as a range <space>.<n> .. <space>.<n> of retired_range (no replaced_by: a vector is not replaced by
    another). A VOA label (schema 8: its VOA row was merged into the VOA replaced_by, merge_voas) is a retired_label
    row; replaced_by always names a live VOA (a foreign key), and the row must be gone already (a trigger)."""
    if kind == "vector":
        space_label, n = label.rsplit(".", 1)
        sid = rc.execute("SELECT id FROM character_space WHERE label = ?", (space_label,)).fetchone()[0]
        rid = rc.execute("SELECT id FROM retired_reason WHERE text = ?", (reason,)).fetchone()
        if rid is None:
            rid = (rc.execute("INSERT INTO retired_reason (text) VALUES (?)", (reason,)).lastrowid,)
        rc.execute("INSERT INTO retired_range (space_id, first, last, reason_id, retired_at) VALUES (?, ?, ?, ?, ?)",
                   (sid, int(n), int(n), rid[0], dt.datetime.now().isoformat(timespec="seconds")))
        return
    rc.execute("INSERT INTO retired_label (label, kind, replaced_by, content_key, reason, retired_at) VALUES (?, ?, ?, ?, ?, ?)",
               (label, kind, replaced_by, content_key, reason, dt.datetime.now().isoformat(timespec="seconds")))


def next_suffix(rc, table, prefix):
    """the largest n of the labels <prefix><n>, of the rows of `table` and of its retired labels (0 if none).
    The labels starting with prefix are the range [prefix, prefix with its last character incremented) in the binary
    order, so both lookups use the label index (substr(label, ...) = prefix scanned every row: 7 s for each new space
    once rcft.db had 2.3 million vectors and 290,000 retired labels)."""
    if not prefix:
        raise ValueError("next_suffix needs a prefix")
    if table == "character_vector":  # schema 7: the largest vector label ever given is the space's label_high
        row = rc.execute("SELECT label_high FROM character_space WHERE label = ?", (prefix[:-1],)).fetchone()
        return row[0] if row else 0
    hi = prefix[:-1] + chr(ord(prefix[-1]) + 1)
    labels = [l for (l,) in rc.execute(f"SELECT label FROM {table} WHERE label >= ? AND label < ?", (prefix, hi))]
    # +kind: not through the index (kind, content_key), which the planner prefers and which walks every retired label
    labels += [l for (l,) in rc.execute("SELECT label FROM retired_label WHERE label >= ? AND label < ? AND +kind = ?",
                                        (prefix, hi, LABEL_KIND[table]))]
    best = 0
    for label in labels:
        rest = label[len(prefix):]
        if rest.isdigit():
            best = max(best, int(rest))
    return best


class Constructions:
    """rcft.db 8: what a construction of a plan is among the stored ones. A construction is stored once (by content
    key) and belongs to one VOA; a VOA has any number of constructions and exactly one vector; a vector has any number
    of VOAs. A plan construction that is not stored can have the canonical form of stored ones (lib/charlib/naming: one
    VOA by construction or by a proven identity); the forms are computed only when a plan brings a key that is not
    stored."""

    def __init__(self, rc, plan_voas, rcft_path):
        self.rc = rc
        self.restate = set()  # the VOAs that got a further construction: their chains are restated before the commit
        stored = {k for (k,) in rc.execute("SELECT content_key FROM construction")}
        unknown = {v["content_key"]: v["construction"] for v in plan_voas if v["content_key"] not in stored}
        self.form_of, self.ids_of_form = {}, {}  # a plan key's canonical form; canonical form -> construction ids
        if unknown:
            rows = rc.execute("SELECT id, spec FROM construction ORDER BY id").fetchall()
            out = json.loads(admin("charlib", "names", "--rcft", rcft_path, input=json.dumps(
                [{"key": f"con:{i}", "spec": json.loads(c)} for i, c in rows]
                + [{"key": f"plan:{k}", "spec": unknown[k]} for k in sorted(unknown)])))
            for x in out["names"]:
                where, _, ref = x["key"].partition(":")
                if not x["canonical"]:  # a described construction has no canonical form: it is only itself
                    continue
                if where == "con":
                    self.ids_of_form.setdefault(x["canonical"], []).append(int(ref))
                else:
                    self.form_of[ref] = x["canonical"]

    def stored(self, content_key):
        """(construction id, VOA id) of the stored construction with this key, or None"""
        return self.rc.execute("SELECT id, voa_id FROM construction WHERE content_key = ?", (content_key,)).fetchone()

    def realizes(self, construction_id, vector_id):
        return vector_id is not None and self.rc.execute("SELECT 1 FROM realization WHERE construction_id = ? AND vector_id = ?",
                                                         (construction_id, vector_id)).fetchone() is not None

    def voas_on(self, vector_id):
        """the ids of the VOAs of a vector (any number)"""
        if vector_id is None:
            return set()
        return {v for (v,) in self.rc.execute("SELECT DISTINCT c.voa_id FROM realization r JOIN construction c ON c.id = r.construction_id "
                                              "WHERE r.vector_id = ?", (vector_id,))}

    def vectors_of(self, voa_id):
        """the vectors of a VOA through its constructions: exactly one, or none after a deletion"""
        return {v for (v,) in self.rc.execute("SELECT DISTINCT r.vector_id FROM realization r JOIN construction c ON c.id = r.construction_id "
                                              "WHERE c.voa_id = ?", (voa_id,))}

    def same_form(self, content_key):
        """the stored constructions with the canonical form of this plan construction (one VOA with it by construction
        or by a proven identity)"""
        return list(self.ids_of_form.get(self.form_of.get(content_key, ""), []))

    def label(self, voa_id):
        return self.rc.execute("SELECT label FROM voa WHERE id = ?", (voa_id,)).fetchone()[0]

    def voa_of(self, construction_id):
        return self.rc.execute("SELECT voa_id FROM construction WHERE id = ?", (construction_id,)).fetchone()[0]

    def pending_elsewhere(self, content_key, vector_id):
        """the labels of the OTHER vectors on which this construction is pending"""
        return [l for (l,) in self.rc.execute("SELECT cv.label FROM pending_construction p JOIN character_vector cv ON cv.id = p.vector_id "
                                              "WHERE p.content_key = ? AND p.vector_id IS NOT ? ORDER BY cv.id", (content_key, vector_id))]

    def added(self, content_key, construction_id):
        """a row was added for this construction: a later construction of the plans with its canonical form is its VOA"""
        form = self.form_of.get(content_key)
        if form:
            self.ids_of_form.setdefault(form, []).append(construction_id)


OTHER_GROUPS_LISTED, OTHER_GROUPS_NAMES = 200, 5  # the report's other_groups: vectors listed, names per vector


def other_groups_report(found, out_dir, stamp):
    """The merged identifications whose construction is one of SEVERAL groups of matching constructions (one group =
    one canonical form): the other groups are found and are neither stored nor pending (an open question; see
    "to_store_them"). The report says so completely: every vector with every other group is written to a
    file beside the merge report, the report itself lists the first vectors and names and COUNTS what it leaves out."""
    if not found:
        return None
    full = {"vectors": found,
            "note": "every merged vector whose identification returned several groups of matching constructions, with every "
                    "other group the plan carries (name, canonical form, kind, md_check, rebuilt, n_constructions). 'truncated': "
                    "the identification itself listed only a part of the matches (its ident_output says how many)"}
    path = out_dir / f"{stamp}-other-groups.json"
    path.write_text(json.dumps(full, indent=1) + "\n")
    listed = found[:OTHER_GROUPS_LISTED]
    n_groups = sum(len(f["other"]) for f in found)
    names_listed = sum(min(len(f["other"]), OTHER_GROUPS_NAMES) for f in listed)
    return {"vectors": len(found), "other_groups": n_groups,
            "list": [{k: f[k] for k in ("vector", "voa", "n_matches", "n_groups", "truncated")} |
                     {"other": [o.get("name") for o in f["other"][:OTHER_GROUPS_NAMES]],
                      "other_not_listed": max(0, len(f["other"]) - OTHER_GROUPS_NAMES)} for f in listed],
            "list_truncated": len(found) > len(listed) or names_listed < n_groups,
            "vectors_not_listed": len(found) - len(listed), "groups_not_listed": n_groups - names_listed,
            "identifications_truncated": sum(1 for f in found if f.get("truncated")),
            "full_list": str(path),
            "note": "merged identifications whose construction is one of several groups of matching constructions (one group = one "
                    "canonical form). The stored construction is the first of a stated order, not a judgment; two groups are not "
                    "known to be one VOA and not known to be two. The other groups are NOT stored and NOT pending. Here the first "
                    f"{OTHER_GROUPS_LISTED} vectors with up to {OTHER_GROUPS_NAMES} other names each; what is left out is counted "
                    "(vectors_not_listed, groups_not_listed, other_not_listed) and is in full in the file full_list",
            "to_store_them": "Storing the other groups (as pending constructions of their vector, or as VOAs by a record) would need: "
                             "(1) `voa-admin rcft check` to pass each other group's spec and row map into the plan (today it passes "
                             "names; the specs are in the identification's ident_output, and a group is verified and rebuilt for its "
                             "representative only); (2) each to be rebuilt and compared with the vector to the merge depth, as the "
                             "chosen one is; (3) each to go through the same placing as any construction (landing): on a vector "
                             "that carries a VOA it is pending unless a construction form, an identity or a record decides, so "
                             f"this merge alone would add up to {n_groups} pending rows; (4) a decision on that volume (a limit, "
                             "another table, or only groups of chosen kinds). Open question; nothing is stored."}


class Occupied:
    """A construction that is not stored arrives on a vector that already carries VOAs. A character vector does not
    determine a VOA, so nothing is decided here: `voa-admin rcft decide` says what is KNOWN (the construction form, the
    proven identities of the database, the record data/voa/same-characters.json), and without that the construction is
    pending. verdict(): 'same' (one VOA with a VOA of the vector: stored as a further construction of it, with how it
    is known), 'different' (recorded as a VOA different from every VOA there: a new VOA with its relations), 'accepted'
    (--accept-on-occupied: a new VOA by a person's word for this merge, no relation: the check fails on the vector until
    a decision is recorded), 'pending' (a row of pending_construction, reported)."""

    def __init__(self, rc, args):
        self.rc, self.args, self.cache = rc, args, {}

    def verdict(self, vector_id, vector_key, vector_label, voa, where, voa_id=None):
        """voa_id: ask against the constructions of that VOA instead of those on the vector (a VOA without a vector)"""
        if voa_id is None:
            rows = self.rc.execute("SELECT v.label, c.content_key, c.spec FROM realization r JOIN construction c ON c.id = r.construction_id "
                                   "JOIN voa v ON v.id = c.voa_id WHERE r.vector_id = ? ORDER BY c.id", (vector_id,)).fetchall()
        else:
            rows = self.rc.execute("SELECT v.label, c.content_key, c.spec FROM construction c JOIN voa v ON v.id = c.voa_id "
                                   "WHERE c.voa_id = ? ORDER BY c.id", (voa_id,)).fetchall()
        key = (vector_key, voa["content_key"], tuple(r[1] for r in rows))
        if key not in self.cache:
            cmd = ["rcft", "decide", "--rcft", self.args.rcft] + (["--decisions", self.args.decisions] if self.args.decisions else [])
            item = {"vector": vector_label, "vector_key": vector_key, "new": {"key": voa["content_key"], "spec": voa["construction"]},
                    "stored": [{"label": l, "key": k, "spec": json.loads(c)} for l, k, c in rows]}
            out = json.loads(admin(*cmd, input=json.dumps({"items": [item]})))["items"][0]
            out["new"]["construction"] = voa["construction"]
            out.update(where)
            v = out.pop("verdict")
            if v == "different":
                # an invariant of the record that the tables hold with ANOTHER value is a conflict: nothing is overwritten,
                # and a record that contradicts the tables places nothing (pending, with the conflict)
                bad = invariant_conflicts(self.rc, out.get("write", {}))
                if bad:
                    out.setdefault("problems", []).append(
                        {"problem": "the record gives an invariant that the tables hold with another value: nothing is overwritten "
                                    "(correct the record, or let its group name the stored value it corrects: \"v1_replaces\")",
                         "conflicts": bad})
                    v = "undecided"
            if v == "undecided":
                v = "accepted" if self.args.accept_on_occupied and not out.get("problems") else "pending"
                if v == "accepted":
                    out["accepted"] = self.args.reason.strip()
            self.cache[key] = (v, out)
        return self.cache[key]

    def report(self):
        out = {"pending": [], "different": [], "same": [], "accepted": []}
        last = {}  # one entry per (vector, construction): the last asked, with the constructions the vector carried then
        for (vector_key, voa_key, _), ve in self.cache.items():
            last[(vector_key, voa_key)] = ve
        for v, e in last.values():
            out[v].append(e)
        out["note"] = ("constructions that arrived on a vector that already carries a VOA. same: one VOA with a VOA of the vector by "
                       "construction, by a proven identity or by a recorded decision: stored as a further construction of it. "
                       "different: stored as a new VOA by a recorded decision, with its relations. accepted: stored as a new VOA by "
                       "--accept-on-occupied (voa-admin rcft same-characters fails on the vector until a decision is recorded). "
                       "pending: nothing is recorded; a row of pending_construction, no VOA. Record a decision in "
                       "data/voa/same-characters.json (or an identity in data/voa/identities.json, then voa-admin rcft identities "
                       "--record) and run scripts/update-rcft-db.py --record-decisions.")
        return out


def landing(cons, occupied, vector_id, vector_key, vector_label, voa, where):
    """What the merge does with one construction of a plan on one vector (vector_id None: the vector is new). Returns
    (action, detail): ('none', None) stored and on this vector; ('realize', construction id) stored without a row map
    on this vector, which is the one vector of its VOA (or its VOA has no vector, after a deletion, and the vector is
    free); ('attach', entry) a further construction of a VOA of the vector, or of a VOA without a vector that it is
    under another spec when the vector is free (entry: "as", "with": the construction of that VOA it is linked to,
    "how", "identities", "reason"); ('new', entry or None) a new VOA (entry: the record that calls it different, with "write", or the
    acceptance); ('pending', entry) a row of pending_construction; ('blocked', text) the result cannot merge: a VOA has
    exactly one character vector (a construction that is pending on another vector is blocked too: it is placed on
    neither until a person has looked). Nothing is decided by the characters."""
    here = cons.voas_on(vector_id)
    got = cons.stored(voa["content_key"])
    if got:
        cid, vid = got
        if cons.realizes(cid, vector_id):
            return "none", None
        vecs = cons.vectors_of(vid)
        if vector_id is not None and vecs == {vector_id}:
            return "realize", cid
        lab = cons.label(vid)
        if vecs:
            return "blocked", (f"the construction {voa['name']} is stored as a construction of the VOA {lab}, whose character vector is "
                               f"another one than {vector_label}: a VOA has exactly one character vector")
        if here:
            return "blocked", (f"the construction {voa['name']} is stored as a construction of the VOA {lab}, which has no vector, and "
                               f"arrives on the vector {vector_label} that carries other VOAs: a person must decide")
        return "realize", cid
    # pending on ANOTHER vector: one construction has one character vector, so it is placed on neither until a person
    # has looked (as a stored construction that arrives on another vector than its VOA's)
    elsewhere = cons.pending_elsewhere(voa["content_key"], vector_id)
    if elsewhere:
        return "blocked", (f"the construction {voa['name']} is pending on {', '.join(elsewhere)} (pending_construction) and arrives on "
                           f"{vector_label}: a construction has exactly one character vector; a person must decide")
    same = cons.same_form(voa["content_key"])
    if same and not any(cons.realizes(c, vector_id) for c in same):
        # the VOAs that this construction is under another spec (one canonical form): every one of them, not the first
        voas = sorted({cons.voa_of(c) for c in same})
        elsewhere = [cons.label(v) for v in voas if cons.vectors_of(v)]
        if elsewhere:
            lab = ", ".join(elsewhere)
            return "blocked", (f"the construction {voa['name']} is the VOA {lab} under another spec (one canonical form), and {lab} does "
                               "not realize this vector: a VOA has exactly one character vector")
        # none of them has a vector (deleted with --allow-delete). As a stored construction of such a VOA ('realize'
        # above): on a free vector the VOA gets this vector and the construction is a further construction of it, by
        # what is known (never by the characters); on a vector that carries other VOAs a person must decide
        lab = ", ".join(cons.label(v) for v in voas)
        if here or len(voas) > 1:
            return "blocked", (f"the construction {voa['name']} is the VOA {lab} under another spec (one canonical form); "
                               + ("these VOAs have no vector" if len(voas) > 1 else "that VOA has no vector")
                               + (f", and {vector_label} carries other VOAs" if here else "") + ": a person must decide")
        v, entry = occupied.verdict(vector_id, vector_key, vector_label, voa, where, voa_id=voas[0])
        if v == "same":
            return "attach", entry
        return "blocked", (f"the construction {voa['name']} has the canonical form of a construction of the VOA {lab}, which has no "
                           "vector, and nothing says how the two are one VOA: a person must decide")
    if not here:
        return "new", None
    v, entry = occupied.verdict(vector_id, vector_key, vector_label, voa, where)
    return {"same": "attach", "different": "new", "accepted": "new", "pending": "pending"}[v], entry


def alias_problems(rc, res, cons, occupied):
    """The constructions of a result that cannot merge (landing 'blocked'): a stored construction, or another spec of a
    stored VOA, on a vector that is not the vector of that VOA. Returns the problems."""
    out = []
    for v in res.get("vectors", []):
        if v["verdict"] != "consistent":
            continue
        got = rc.execute("SELECT id, label FROM character_vector WHERE content_key = ?", (v["content_key"],)).fetchone()
        for voa in voas_of(v):
            act, detail = landing(cons, occupied, got[0] if got else None, v["content_key"], got[1] if got else f"a = {dumps(v['a'])}", voa, {})
            if act == "blocked":
                out.append(detail)
    return out


def take_pending(rc, content_key, vector_id, report, placed_as):
    """The pending row of a construction on the vector where it is placed is removed (the construction is stored now;
    the triggers keep the two tables disjoint), and reported in full: its first_seen and source are in no other row.
    Only THAT vector's row: a pending row of the construction on another vector blocks the placing (landing)."""
    row = rc.execute("SELECT p.name, p.first_seen, p.source, p.row_map, cv.label FROM pending_construction p JOIN character_vector cv "
                     "ON cv.id = p.vector_id WHERE p.content_key = ? AND p.vector_id = ?", (content_key, vector_id)).fetchone()
    if row is None:
        return
    rc.execute("DELETE FROM pending_construction WHERE content_key = ? AND vector_id = ?", (content_key, vector_id))
    report.setdefault("pending_placed", []).append({"content_key": content_key, "vector": row[4], "name": row[0], "first_seen": row[1],
                                                    "source": row[2], "row_map": json.loads(row[3]), "placed_as": placed_as})


def repoint_retired(rc, content_key, label, report):
    """A retired VOA label whose construction was pending (the migration to schema 8 took its replaced_by away: nothing
    said which VOA the construction is) points to the VOA in which the construction is placed now. Reported."""
    for (old,) in rc.execute("SELECT label FROM retired_label WHERE kind = 'voa' AND content_key = ? AND replaced_by IS NULL "
                             "AND instr(reason, '[schema 8: its construction ') > 0", (content_key,)).fetchall():
        rc.execute("UPDATE retired_label SET replaced_by = ?, reason = reason || ? WHERE kind = 'voa' AND label = ?",
                   (label, f" [placed {dt.date.today().isoformat()}: its construction is a construction of {label}]", old))
        report.setdefault("retired_labels_repointed", []).append({"label": old, "replaced_by": label, "content_key": content_key})


def new_voa(rc, c, voa, vector_id, report, cons):
    """A new VOA with its defining (and primary) construction and its realization; returns (VOA id, construction id).
    The label is numbered after the largest one, live or retired."""
    slug = c_slug(c)
    k = next_suffix(rc, "voa", f"V{slug}.") + 1
    take_pending(rc, voa["content_key"], vector_id, report, f"the VOA V{slug}.{k}")
    # the primary construction is set once its row exists (the foreign key is deferred to the commit)
    vid = rc.execute("INSERT INTO voa (label, c, primary_construction, reference) VALUES (?, ?, 0, ?)",
                     (f"V{slug}.{k}", c, voa.get("reference"))).lastrowid
    cid = rc.execute("INSERT INTO construction (content_key, spec, name, name_tex, family, voa_id, how) VALUES (?, ?, ?, ?, ?, ?, 'defining')",
                     (voa["content_key"], canonical(voa["construction"]), voa["name"], voa["name_tex"], voa["family"], vid)).lastrowid
    rc.execute("UPDATE voa SET primary_construction = ? WHERE id = ?", (cid, vid))
    rc.execute("INSERT INTO realization (construction_id, vector_id, row_map) VALUES (?, ?, ?)", (cid, vector_id, dumps(voa["row_map"])))
    repoint_retired(rc, voa["content_key"], f"V{slug}.{k}", report)
    cons.added(voa["content_key"], cid)
    for k_ in ("voas", "constructions", "realizations"):
        report["added"][k_] = report["added"].get(k_, 0) + 1
    return vid, cid


def attach_construction(rc, entry, voa, vector_id, report, cons):
    """A further construction of a stored VOA, with how it is known to be that VOA: a statement about this construction
    and the stored one `voa-admin rcft decide` names (entry["with"]: same_as), with the identities or the reason of
    THAT link. Returns its id. The chain of the VOA is restated afterwards (restate_voas)."""
    vid, vlabel = rc.execute("SELECT id, label FROM voa WHERE label = ?", (entry["as"],)).fetchone()
    how = entry["how"]
    if how not in ("construction", "identity", "theorem", "decision"):
        raise RuntimeError(f"{voa['name']} as a construction of {vlabel}: how = {how!r} is no way of knowing that two constructions are one VOA")
    same_as = rc.execute("SELECT id FROM construction WHERE content_key = ? AND voa_id = ?", (entry.get("with"), vid)).fetchone()
    if same_as is None:
        raise RuntimeError(f"{voa['name']} as a construction of {vlabel}: the construction it is linked to ({str(entry.get('with'))[:12]}) "
                           f"is not a construction of {vlabel}")
    known = {i for (i,) in rc.execute("SELECT id FROM identity")}
    missing = [i for i in entry.get("identities", []) if i not in known] if how == "identity" else []
    if how == "identity" and (missing or not entry.get("identities")):
        raise RuntimeError(f"{voa['name']} as a construction of {vlabel} by identity: " +
                           (f"{missing} are no identities of this database (voa-admin rcft identities --record)" if missing else
                            "no identity is named"))
    take_pending(rc, voa["content_key"], vector_id, report, f"a construction of {vlabel}")
    cid = rc.execute("INSERT INTO construction (content_key, spec, name, name_tex, family, voa_id, how, reason, same_as) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
                     (voa["content_key"], canonical(voa["construction"]), voa["name"], voa["name_tex"], voa["family"], vid, how,
                      entry.get("reason") if how in ("theorem", "decision") else None, same_as[0])).lastrowid
    for i in entry.get("identities", []) if how == "identity" else []:
        rc.execute("INSERT INTO construction_identity (construction_id, identity_id) VALUES (?, ?)", (cid, i))
    rc.execute("INSERT INTO realization (construction_id, vector_id, row_map) VALUES (?, ?, ?)", (cid, vector_id, dumps(voa["row_map"])))
    repoint_retired(rc, voa["content_key"], vlabel, report)
    cons.added(voa["content_key"], cid)
    for k_ in ("constructions", "realizations"):
        report["added"][k_] = report["added"].get(k_, 0) + 1
    report.setdefault("further_constructions", []).append(
        {"voa": entry["as"], "content_key": voa["content_key"], "name": voa["name"], "how": how, "same_as": entry["with"],
         **({"identities": entry["identities"]} if how == "identity" else {}), **({"reason": entry["reason"]} if entry.get("reason") else {})})
    cons.restate.add(vid)
    return cid


def invariant_conflicts(rc, write, voa_id_of=None):
    """The invariants of a record's rows (`voa-admin rcft decide`, "write") that the tables hold with ANOTHER value and
    that the record does not say it corrects ("replaces": the stored value). The tokens are labels, or ids through
    voa_id_of; "(new)" has no stored value."""
    out = []
    for iv in write.get("invariants", []):
        if voa_id_of is not None:
            vid = voa_id_of.get(iv["voa"])
        else:
            got = rc.execute("SELECT id FROM voa WHERE label = ?", (iv["voa"],)).fetchone()
            vid = got[0] if got else None
        if vid is None:
            continue
        have = rc.execute("SELECT value, source FROM voa_invariant WHERE voa_id = ? AND kind = ?", (vid, iv["kind"])).fetchone()
        if have and have[0] != iv["value"] and iv.get("replaces") != have[0]:
            out.append({"voa": rc.execute("SELECT label FROM voa WHERE id = ?", (vid,)).fetchone()[0], "kind": iv["kind"],
                        "stored": {"value": have[0], "source": have[1]}, "recorded": {"value": iv["value"], "source": iv["source"]}})
    return out


def relation_row(rc, rid):
    """a relation in full, with the labels of its members: what a report shows of a relation that is removed"""
    cols = ("id", "vector_id", "status", "evidence_kind", "evidence", "reference", "decided_by", "decided_at")
    row = dict(zip(cols, rc.execute(f"SELECT {', '.join(cols)} FROM vector_relation WHERE id = ?", (rid,)).fetchone()))
    row["vector"] = rc.execute("SELECT label FROM character_vector WHERE id = ?", (row.pop("vector_id"),)).fetchone()[0]
    row["members"] = [l for (l,) in rc.execute("SELECT v.label FROM vector_relation_member m JOIN voa v ON v.id = m.voa_id "
                                               "WHERE m.relation_id = ? ORDER BY v.id", (rid,))]
    return row


def write_relations(rc, vector_id, write, voa_id_of, report):
    """The rows of vector_relation, its members and voa_invariant that a record gives (`voa-admin rcft decide`, "write"):
    voa_id_of maps the tokens of the plan (labels, "(new)") to VOA ids. Nothing is overwritten or removed without a
    record of it:
      - an invariant the tables hold with the same value is left as it is; with ANOTHER value it is a conflict and the
        write is refused (RuntimeError: the callers look first, invariant_conflicts), unless the record names the stored
        value it corrects ("replaces"): then the row is replaced and the old row is reported in full
        (report["invariants_replaced"]);
      - a relation `different` over a set of VOAs replaces the stored ones over a part of that set (they are implied):
        each replaced relation is reported in full (report["relations_replaced"]); an identical one is not written twice.
    Returns the numbers (relations, invariants) written."""
    n = n_inv = 0
    bad = invariant_conflicts(rc, write, voa_id_of)
    if bad:
        raise RuntimeError(f"an invariant of the record differs from the stored one and nothing is overwritten: {bad}")
    for iv in write.get("invariants", []):
        vid = voa_id_of[iv["voa"]]
        have = rc.execute("SELECT value, source FROM voa_invariant WHERE voa_id = ? AND kind = ?", (vid, iv["kind"])).fetchone()
        if have is None:
            rc.execute("INSERT INTO voa_invariant (voa_id, kind, value, source) VALUES (?, ?, ?, ?)", (vid, iv["kind"], iv["value"], iv["source"]))
            n_inv += 1
        elif have[0] != iv["value"]:  # the record corrects the stored value, and says so
            rc.execute("UPDATE voa_invariant SET value = ?, source = ? WHERE voa_id = ? AND kind = ?", (iv["value"], iv["source"], vid, iv["kind"]))
            report.setdefault("invariants_replaced", []).append(
                {"voa": rc.execute("SELECT label FROM voa WHERE id = ?", (vid,)).fetchone()[0], "kind": iv["kind"],
                 "replaced": {"value": have[0], "source": have[1]}, "by": {"value": iv["value"], "source": iv["source"]},
                 "note": "the record names the stored value it corrects (v1_replaces)"})
            n_inv += 1
    for rel in write.get("relations", []):
        members = {voa_id_of[m] for m in rel["members"]}
        if len(members) < 2:
            continue
        same = False
        for rid, status in rc.execute("SELECT id, status FROM vector_relation WHERE vector_id = ?", (vector_id,)).fetchall():
            have = {m for (m,) in rc.execute("SELECT voa_id FROM vector_relation_member WHERE relation_id = ?", (rid,))}
            if status == rel["status"] and have == members:
                same = True
            elif status == "different" and rel["status"] == "different" and have < members:
                report.setdefault("relations_replaced", []).append(
                    {"replaced": relation_row(rc, rid), "by_a_relation_over": sorted(rel["members"]),
                     "why": "a relation `different` over a larger set of VOAs of the vector implies it"})
                rc.execute("DELETE FROM vector_relation_member WHERE relation_id = ?", (rid,))
                rc.execute("DELETE FROM vector_relation WHERE id = ?", (rid,))
        if same:
            continue
        rid = rc.execute("INSERT INTO vector_relation (vector_id, status, evidence_kind, evidence, reference, decided_by, decided_at) "
                         "VALUES (?, ?, ?, ?, ?, ?, ?)", (vector_id, rel["status"], rel.get("evidence_kind"), rel.get("evidence"),
                                                          rel.get("reference"), rel["decided_by"], rel["decided_at"])).lastrowid
        for m in sorted(members):
            rc.execute("INSERT INTO vector_relation_member (relation_id, voa_id) VALUES (?, ?)", (rid, m))
        n += 1
    return n, n_inv


def add_pending(rc, vector_id, voa, source, report):
    """A construction that nothing places: a row of pending_construction (once per construction and vector)"""
    if rc.execute("SELECT 1 FROM pending_construction WHERE content_key = ? AND vector_id = ?", (voa["content_key"], vector_id)).fetchone():
        return False
    rc.execute("INSERT INTO pending_construction (content_key, vector_id, spec, name, name_tex, family, row_map, first_seen, source) "
               "VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
               (voa["content_key"], vector_id, canonical(voa["construction"]), voa["name"], voa["name_tex"], voa["family"],
                dumps(voa["row_map"]), dt.datetime.now().isoformat(timespec="seconds"), source))
    report["added"]["pending"] = report["added"].get("pending", 0) + 1
    return True


def place(rc, cons, occupied, vector_id, vector_key, vector_label, c, voa, where, report):
    """One construction of a plan on one vector of rcft.db, written. Returns the action taken (landing)."""
    act, detail = landing(cons, occupied, vector_id, vector_key, vector_label, voa, where)
    if act == "blocked":
        raise RuntimeError(detail)  # prechecked (alias_problems); here only through what this merge wrote before
    if act == "realize":
        rc.execute("INSERT INTO realization (construction_id, vector_id, row_map) VALUES (?, ?, ?)", (detail, vector_id, dumps(voa["row_map"])))
        report["added"]["realizations"] = report["added"].get("realizations", 0) + 1
    elif act == "attach":
        attach_construction(rc, detail, voa, vector_id, report, cons)
    elif act == "new":
        here = {l: i for i, l in rc.execute("SELECT DISTINCT v.id, v.label FROM realization r JOIN construction c ON c.id = r.construction_id "
                                            "JOIN voa v ON v.id = c.voa_id WHERE r.vector_id = ?", (vector_id,))}
        vid, _ = new_voa(rc, c, voa, vector_id, report, cons)
        if detail and detail.get("write"):
            here["(new)"] = vid
            n_rel, n_inv = write_relations(rc, vector_id, detail["write"], here, report)
            report["added"]["relations"] = report["added"].get("relations", 0) + n_rel
            report["added"]["invariants"] = report["added"].get("invariants", 0) + n_inv
    elif act == "pending":
        add_pending(rc, vector_id, voa, " ".join(str(where.get(k, "")) for k in ("host", "method", "atlas_id", "c")).strip() or "merge", report)
    return act


RANK = {"open": 0, "identified": 1, "classified": 2}  # a vector's status only moves up


def voas_of(v):
    """the VOAs a plan vector carries: several for a seeded vector (equal characters) or when several results of its
    space name different constructions (combine_results), the identification otherwise"""
    if v.get("voas"):
        return v["voas"]
    return [v["voa"]] if v.get("status") in ("identified", "classified") and v.get("voa") else []


def is_counted(res):
    """a result over the vector limit: only its number of candidates merges (completeness `counted`)"""
    return res.get("counted") is not None


def new_completeness(old, res):
    """partial -> counted / bootstrap / classification, counted -> bootstrap / classification; never downgraded"""
    want = "counted" if is_counted(res) else res.get("completeness", "bootstrap")
    if old is None:
        return want
    if old == "partial" and want in ("counted", "bootstrap", "classification"):
        return want
    if old == "counted" and want in ("bootstrap", "classification"):
        return want
    return old


def new_candidate_count(old_completeness, old_count, res):
    """the count of a counted result, while the space is (or becomes) counted; an analysed space keeps its old count"""
    if is_counted(res) and new_completeness(old_completeness, res) == "counted":
        return res["counted"]
    return old_count


def new_candidate_state(completeness, count_written, old_state):
    """a count this merge writes is the snapshot's number of candidate vectors, so a counted space it writes is
    'pending' until scripts/set-space-counts.py sets an exact count; a space that is no longer counted has no state"""
    if completeness != "counted":
        return None
    return "pending" if count_written or old_state is None else old_state


def needs_write(rc, space_id, res, allow_delete, cons, store, occupied):
    """does merging this result change rcft.db (a new vector, a status upgrade, a construction, a realization, a
    pending row, a deletion, completeness)?"""
    old, old_count = rc.execute("SELECT completeness, candidate_count FROM character_space WHERE id = ?", (space_id,)).fetchone()
    if new_completeness(old, res) != old or new_candidate_count(old, old_count, res) != old_count:
        return True
    if is_counted(res):  # no vectors: nothing else to write
        return False
    # schema 7: the candidates (open unless a row says otherwise) and the rows of the identified / classified ones
    skey = res["space"]["content_key"]
    consistent = [v for v in res["vectors"] if v["verdict"] == "consistent"]
    deleting = allow_delete and res["method"] != "seed"
    # every candidate only when deletions are possible; else the result's own vectors
    have = {k: (None, "open", None) for k in (store.keys(skey) if deleting else store.member_keys(skey, consistent))}
    have.update({k: (vid, st, lab) for vid, k, st, lab in rc.execute("SELECT id, content_key, status, label FROM character_vector WHERE space_id = ?", (space_id,))})
    if deleting and set(have) - {v["content_key"] for v in consistent}:
        return True
    for v in consistent:
        if v["content_key"] not in have or RANK[v["status"]] > RANK[have[v["content_key"]][1]]:
            return True
        vid, _, vlabel = have[v["content_key"]]
        for voa in voas_of(v):
            if vid is None:  # no row yet: the vector becomes one with its first VOA
                return True
            act, _ = landing(cons, occupied, vid, v["content_key"], vlabel, voa, {})
            if act == "none":
                continue
            if act == "pending" and rc.execute("SELECT 1 FROM pending_construction WHERE content_key = ? AND vector_id = ?",
                                               (voa["content_key"], vid)).fetchone():
                continue  # listed already: nothing new to write
            return True
    return False


UNTOUCHED_BY_VOA_MERGES = ("voa", "construction", "construction_identity", "vector_relation", "vector_relation_member", "voa_invariant",
                           "pending_construction", "retired_label", "meta")  # the tables the merges of VOAs and the record write


def table_digests(rc, skip=UNTOUCHED_BY_VOA_MERGES):
    """sha256 of every row of every table that an operation on VOAs must leave alone (rows in rowid order)"""
    out = {}
    for (t,) in rc.execute("SELECT name FROM sqlite_master WHERE type = 'table' AND name NOT LIKE 'sqlite_%' ORDER BY name").fetchall():
        if t in skip:
            continue
        h = hashlib.sha256()
        n = 0
        sql = rc.execute("SELECT sql FROM sqlite_master WHERE type = 'table' AND name = ?", (t,)).fetchone()[0]
        ncols = len(rc.execute(f"SELECT * FROM {t} LIMIT 0").description)
        order = "rowid" if "WITHOUT ROWID" not in sql.upper() else ", ".join(str(i) for i in range(1, ncols + 1))  # retired_range
        for row in rc.execute(f"SELECT * FROM {t} ORDER BY {order}"):
            h.update(repr(row).encode())
            n += 1
        out[t] = [n, h.hexdigest()]
    return out


def voa_constructions(rc, voa_ids):
    """the constructions of these VOAs with what each says: {id: {"id", "key", "spec", "name", "voa", "how", "same_as",
    "reason", "identities"}}"""
    out = {}
    for vid in voa_ids:
        for cid, key, spec, name, how, same_as, reason in rc.execute(
                "SELECT id, content_key, spec, name, how, same_as, reason FROM construction WHERE voa_id = ? ORDER BY id", (vid,)).fetchall():
            out[cid] = {"id": cid, "key": key, "spec": json.loads(spec), "name": name, "voa": vid, "how": how, "same_as": same_as, "reason": reason,
                        "identities": sorted(i for (i,) in rc.execute("SELECT identity_id FROM construction_identity WHERE construction_id = ?", (cid,)))}
    return out


def chains(rcft_path, jobs):
    """`voa-admin rcft chain`: THE CHAIN of each VOA (the rule is C++, one function). jobs: [{"voa": label, "root": key,
    "constructions": {id: row of voa_constructions}, "links": [{a, b, how, reason} by content key]}]. Returns the answers
    in order."""
    if not jobs:
        return []
    doc = {"voas": [{"voa": j["voa"], "root": j["root"], "links": j["links"],
                     "constructions": [{"key": c["key"], "spec": c["spec"], "id": c["id"]} for c in j["constructions"].values()]} for j in jobs]}
    return json.loads(admin("rcft", "chain", "--rcft", rcft_path, input=json.dumps(doc)))["voas"]


def recorded_links_of(cons):
    """the recorded links that the rows hold: every construction that is its VOA by a theorem or a decision, with the
    construction it names (same_as) and the text of THAT theorem or decision"""
    return [{"a": c["key"], "b": cons[c["same_as"]]["key"], "how": c["how"], "reason": c["reason"]}
            for c in cons.values() if c["how"] in ("theorem", "decision") and c["same_as"] in cons]


def says(c, cons):
    """what a construction says, for a report"""
    return {"how": c["how"], "same_as": cons[c["same_as"]]["key"] if c["same_as"] in cons else c["same_as"],
            **({"reason": c["reason"]} if c["reason"] else {}), **({"identities": c["identities"]} if c["identities"] else {})}


def apply_chain(rc, cons, answer, label):
    """Writes the statements of a chain into the rows. Returns (restated, links_dropped): the rows whose statement
    changed, each with what it said and what it says, and the recorded links (theorem, decision) that no row holds any
    more because both constructions are joined by stronger links: with their text, in full. Nothing changes silently."""
    by_key = {c["key"]: c for c in cons.values()}
    restated = []
    for st in answer["statements"]:
        c = by_key[st["key"]]
        new = {"how": st["how"], "same_as": by_key[st["same_as"]]["id"], "reason": st["reason"], "identities": sorted(st["identities"])}
        if (c["how"], c["same_as"], c["reason"], c["identities"]) == (new["how"], new["same_as"], new["reason"], new["identities"]):
            continue
        before = says(c, cons)
        rc.execute("UPDATE construction SET how = ?, reason = ?, same_as = ? WHERE id = ?", (new["how"], new["reason"], new["same_as"], c["id"]))
        rc.execute("DELETE FROM construction_identity WHERE construction_id = ?", (c["id"],))
        for i in new["identities"]:
            rc.execute("INSERT INTO construction_identity (construction_id, identity_id) VALUES (?, ?)", (c["id"], i))
        c.update(new)
        restated.append({"voa": label, "construction": c["key"], "name": c["name"], "said": before, "says": says(c, cons)})
    held = {(c["key"], cons[c["same_as"]]["key"], c["how"], c["reason"]) for c in cons.values() if c["how"] in ("theorem", "decision")}
    held |= {(b, a, h, r) for a, b, h, r in held}
    dropped = [dict(l, voa=label, a_name=by_key[l["a"]]["name"], b_name=by_key[l["b"]]["name"])
               for l in answer["links_not_used"] if (l["a"], l["b"], l["how"], l["reason"]) not in held]
    return restated, dropped


def restate_voas(rc, rcft_path, voa_ids, report):
    """The chain of each of these VOAs, computed again from what is known now (their constructions, the identities of
    the database, the recorded links the rows hold) and written where it differs. report["restated"]: every changed
    row with what it said before; report["links_dropped"]: recorded links no row holds any more, in full."""
    jobs = []
    for vid in sorted(voa_ids):
        cons = voa_constructions(rc, [vid])
        if len(cons) < 2:
            continue
        root = [c for c in cons.values() if c["how"] == "defining"]
        (label,) = rc.execute("SELECT label FROM voa WHERE id = ?", (vid,)).fetchone()
        if len(root) != 1:
            raise RuntimeError(f"{label} has {len(root)} defining constructions")
        jobs.append({"voa": label, "root": root[0]["key"], "constructions": cons, "links": recorded_links_of(cons)})
    for job, answer in zip(jobs, chains(rcft_path, jobs)):
        if answer["unreached"]:
            names = [c["name"] for c in job["constructions"].values() if c["key"] in answer["unreached"]]
            raise RuntimeError(f"{job['voa']}: nothing links its constructions {names} to its defining construction")
        restated, dropped = apply_chain(rc, job["constructions"], answer, job["voa"])
        if restated:
            report.setdefault("restated", []).extend(restated)
        if dropped:
            report.setdefault("links_dropped", []).extend(dropped)


def merge_voas(rc, rcft_path, keep, gone, link, why):
    """rcft.db 8: the VOA `gone` IS the VOA `keep` (ids): its constructions become constructions of `keep`, its label is
    retired with replaced_by (old links redirect), and nothing is lost.
    `link` says how that is known: {"how": construction | identity | theorem | decision, "from": the content key of a
    construction of `gone`, "with": one of `keep`, "reason": for a theorem or a decision}. It is a statement about
    THOSE two constructions (`voa-admin rcft twice` / `decide --record` name them; for --also the two defining ones),
    never about "the first construction" of a VOA. What every construction of the merged VOA then says is its chain
    (`voa-admin rcft chain`): the constructions of `gone` keep their links among themselves, the one that is linked to
    `keep` says so, and the former defining construction of `gone` is linked through them; a recorded decision stays
    with its own text on a construction it is about.
    Refused when a relation calls the two different, when their vectors differ (a VOA has exactly one), when their
    invariants disagree, or when nothing links them. `why`: the reason text of the retired label.
    Returns what was done, with every row that changed or went in full."""
    (kl,), (gl, gref, gprimary) = (rc.execute("SELECT label FROM voa WHERE id = ?", (keep,)).fetchone(),
                                   rc.execute("SELECT label, reference, primary_construction FROM voa WHERE id = ?", (gone,)).fetchone())
    vec = lambda v: {x for (x,) in rc.execute("SELECT DISTINCT r.vector_id FROM realization r JOIN construction c ON c.id = r.construction_id WHERE c.voa_id = ?", (v,))}
    if vec(keep) != vec(gone) or len(vec(keep)) != 1:
        raise RuntimeError(f"{gl} and {kl} do not have one and the same character vector")
    if rc.execute("SELECT 1 FROM vector_relation vr JOIN vector_relation_member a ON a.relation_id = vr.id AND a.voa_id = ? "
                  "JOIN vector_relation_member b ON b.relation_id = vr.id AND b.voa_id = ? WHERE vr.status = 'different'", (keep, gone)).fetchone():
        raise RuntimeError(f"{gl} and {kl} are recorded as different VOAs (vector_relation): remove that relation first if it is wrong")
    how, reason = link.get("how"), link.get("reason")
    if how not in ("construction", "identity", "theorem", "decision"):
        raise RuntimeError(f"{gl} into {kl}: how = {how!r} is not a way of knowing that two constructions are one VOA; it is one of "
                           "construction, identity, theorem, decision (equal characters are none of them, and an empty `how` is no decision)")
    if (how in ("theorem", "decision")) != bool(reason and reason.strip()):
        raise RuntimeError(f"{gl} into {kl}: how = {how!r} needs " + ("a reason" if how in ("theorem", "decision") else "no reason"))
    # ---- the chain of the merged VOA, before anything is written
    cons = voa_constructions(rc, [keep, gone])
    by_key = {c["key"]: c for c in cons.values()}
    a, b = by_key.get(link.get("from")), by_key.get(link.get("with"))
    if a is None or b is None or a["voa"] != gone or b["voa"] != keep:
        raise RuntimeError(f"{gl} into {kl}: the link must name a construction of {gl} (from) and one of {kl} (with)")
    (root,) = [c for c in cons.values() if c["voa"] == keep and c["how"] == "defining"]
    (gdef,) = [c for c in cons.values() if c["voa"] == gone and c["how"] == "defining"]
    links = recorded_links_of(cons) + ([{"a": a["key"], "b": b["key"], "how": how, "reason": reason.strip()}] if how in ("theorem", "decision") else [])
    (answer,) = chains(rcft_path, [{"voa": kl, "root": root["key"], "constructions": cons, "links": links}])
    if answer["unreached"]:
        names = [by_key[k]["name"] for k in answer["unreached"]]
        raise RuntimeError(f"{gl} into {kl}: nothing links {names} to {kl} (not by construction, not by an identity of this database, "
                           "not by a recorded theorem or decision)")
    out = {"label": gl, "replaced_by": kl, "how": how, "from": a["name"], "with": b["name"],
           **({"identities": link.get("identities", [])} if how == "identity" else {}), **({"reason": reason.strip()} if how in ("theorem", "decision") else {})}
    # ---- invariants: equal ones are one row; different ones refuse the merge
    for kind, value, source in rc.execute("SELECT kind, value, source FROM voa_invariant WHERE voa_id = ?", (gone,)).fetchall():
        have = rc.execute("SELECT value, source FROM voa_invariant WHERE voa_id = ? AND kind = ?", (keep, kind)).fetchone()
        if have is None:
            rc.execute("UPDATE voa_invariant SET voa_id = ? WHERE voa_id = ? AND kind = ?", (keep, gone, kind))
        elif have[0] != value:
            raise RuntimeError(f"{gl} and {kl} have different invariants of kind {kind}: {value} and {have[0]}")
        else:  # the same value twice: one row stays; the other row is reported in full (its source can differ)
            rc.execute("DELETE FROM voa_invariant WHERE voa_id = ? AND kind = ?", (gone, kind))
            out.setdefault("invariants_equal_and_dropped", []).append({"voa": gl, "kind": kind, "value": value, "source": source,
                                                                       "kept": {"voa": kl, "value": have[0], "source": have[1]}})
    # ---- relations: the members move; a relation that is left with one member says nothing and goes, reported in full
    for (rid,) in rc.execute("SELECT relation_id FROM vector_relation_member WHERE voa_id = ?", (gone,)).fetchall():
        before = relation_row(rc, rid)
        if rc.execute("SELECT 1 FROM vector_relation_member WHERE relation_id = ? AND voa_id = ?", (rid, keep)).fetchone():
            rc.execute("DELETE FROM vector_relation_member WHERE relation_id = ? AND voa_id = ?", (rid, gone))
        else:
            rc.execute("UPDATE vector_relation_member SET voa_id = ? WHERE relation_id = ? AND voa_id = ?", (keep, rid, gone))
        if rc.execute("SELECT COUNT(*) FROM vector_relation_member WHERE relation_id = ?", (rid,)).fetchone()[0] < 2:
            rc.execute("DELETE FROM vector_relation_member WHERE relation_id = ?", (rid,))  # a relation about one VOA says nothing
            rc.execute("DELETE FROM vector_relation WHERE id = ?", (rid,))
            out.setdefault("relations_removed", []).append({"removed": before, "why": f"its members {gl} and {kl} are one VOA now"})
    # ---- the constructions: what each says (the chain), then they move
    restated, dropped = apply_chain(rc, cons, answer, kl)
    if gref is not None:  # the remarks on the VOA that goes stay with the construction that defined it
        rc.execute("UPDATE construction SET reference = CASE WHEN reference IS NULL THEN ? ELSE reference || ' ' || ? END WHERE id = ?",
                   (gref, gref, gdef["id"]))
    moved = rc.execute("UPDATE construction SET voa_id = ? WHERE voa_id = ?", (keep, gone)).rowcount
    rc.execute("UPDATE retired_label SET replaced_by = ? WHERE kind = 'voa' AND replaced_by = ?", (kl, gl))  # chains are re-pointed
    rc.execute("DELETE FROM voa WHERE id = ?", (gone,))
    retire(rc, "voa", gl, gdef["key"], kl, why)
    out.update({"constructions_moved": moved, "restated": restated,
                "voa_row_removed": {"label": gl, "reference": gref, "primary_construction": cons[gprimary]["key"] if gprimary in cons else gprimary}})
    if dropped:
        out["links_dropped"] = dropped
    return out


def voa_state(rc):
    """what an operation on VOAs must keep: every construction with its spec and name, every realization, the vectors
    with a VOA, the other tables"""
    return {"constructions": rc.execute("SELECT id, content_key, spec, name, name_tex, family FROM construction ORDER BY id").fetchall(),
            "realizations": rc.execute("SELECT construction_id, vector_id, row_map FROM realization ORDER BY 1, 2").fetchall(),
            "identified_without_voa": rc.execute("SELECT COUNT(*) FROM character_vector cv WHERE NOT EXISTS "
                                                 "(SELECT 1 FROM realization r WHERE r.vector_id = cv.id)").fetchone()[0],
            "meta": rc.execute("SELECT key, value FROM meta WHERE key != 'updated_at' ORDER BY key").fetchall(),
            "tables": table_digests(rc, skip=UNTOUCHED_BY_VOA_MERGES + ("realization",))}


def state_problems(before, after, names_too=False):
    out = []
    strip = (lambda rows: rows) if names_too else (lambda rows: [x[:3] for x in rows])  # ids, keys, specs never change
    if strip(after["constructions"]) != strip(before["constructions"]):
        out.append("a construction changed or is gone (id, content key or spec)")
    if after["realizations"] != before["realizations"]:
        out.append("a realization changed")
    if after["tables"] != before["tables"]:
        out.append("another table changed: " + ", ".join(t for t in before["tables"] if after["tables"].get(t) != before["tables"][t]))
    if after["meta"] != before["meta"]:
        out.append("meta changed")
    if after["identified_without_voa"] != before["identified_without_voa"]:
        out.append(f"{after['identified_without_voa']} identified or classified vectors have no VOA (before: {before['identified_without_voa']})")
    return out


def local_copy(dbdir, conns, tag, keep=5):
    """VACUUM INTO <dbdir>/backups/<name>-<tag>-<ts>.db for each (name, connection); the newest `keep` of each are kept.
    Returns the paths. Two runs within one second (the tests) wait: VACUUM INTO refuses an existing file."""
    bdir = dbdir / "backups"
    bdir.mkdir(parents=True, exist_ok=True)
    ts = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    while any((bdir / f"{name}-{tag}-{ts}.db").exists() for name in conns):
        time.sleep(1)
        ts = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    out = []
    for name, conn in conns.items():
        conn.execute("VACUUM INTO ?", (str(bdir / f"{name}-{tag}-{ts}.db"),))
        out.append(str(bdir / f"{name}-{tag}-{ts}.db"))
        for old in sorted(bdir.glob(f"{name}-{tag}-*.db"))[:-keep]:
            old.unlink()
    return out


def same_characters_report(args):
    """`voa-admin rcft same-characters` after a write: the check of schema 8, as a part of a report"""
    r = subprocess.run([str(VOA_ADMIN), "rcft", "same-characters", "--rcft", args.rcft], text=True, capture_output=True)
    try:
        sc = json.loads(r.stdout)
        return {"ok": sc["ok"], "vectors_with_several_voas": sc["vectors_with_several_voas"], "verdicts": sc["verdicts"], "counts": sc["counts"],
                "problems": sc["problems"][:50], "n_problems": len(sc["problems"]), "pending_constructions": sc["pending_constructions"],
                "undecided": [v["vector"] for v in sc["vectors"] if v["verdict"] == "undecided"]}
    except (ValueError, KeyError):
        return {"ok": False, "error": r.stderr[-2000:]}


def merge_stored_twice(args, dbdir):
    """--merge-stored-twice (rcft.db 8): the VOAs of one vector that are ONE VOA by construction or by a proven identity
    become one VOA: the one with the smallest id keeps its label, the constructions of the others become its
    constructions, their labels are retired with replaced_by. The plan and its proofs are `voa-admin rcft twice`: for
    every VOA that goes, the link between ONE of its constructions and one of the VOA it joins (never its first
    construction as a stand-in). Here: backups, one transaction on rcft.db, and the checks that nothing else changed.
    --also KEEP=MERGE --reason: two VOAs of one vector that a person decides to be one VOA (how = 'decision'); the
    reason is used for the pairs given with --also and for nothing else. A set whose link is not known is not merged:
    an empty `how` never becomes a decision."""
    ensure_dbs(args)  # a schema-7 file stops there: scripts/migrate-schema8.py
    also = []
    for item in args.also:
        keep, sep, ret = item.partition("=")
        if not sep or not keep or not ret:
            sys.exit(f"--also {item}: KEEP=MERGE is wanted (two VOA labels)")
        also.append((keep, ret))
    if also and not args.reason.strip():
        sys.exit("--also needs --reason: why the two are one VOA (who, when, why)")
    cmd = ["rcft", "twice", "--rcft", args.rcft, "--depth", args.depth]
    if args.charlib_cache:
        cmd += ["--charlib-cache", args.charlib_cache]
    if also:
        cmd += ["--pairs", ",".join(f"{k}={r}" for k, r in also)]
    plan = json.loads(admin(*cmd))
    if plan.get("pair_problems"):
        sys.exit("--also: " + "; ".join(plan["pair_problems"]))
    rc0 = sqlite3.connect(f"file:{args.rcft}?mode=ro", uri=True)
    for st in plan["sets"]:
        for m in st["merge"]:
            # a pair of --also: the person's decision, with the reason given for THESE pairs; the two VOAs are named by
            # their defining constructions ("from", "with" of the plan). Nothing else gets that reason.
            if st.get("pair") and not m["how"]["how"]:
                m["how"] = dict(m["how"], how="decision", reason=args.reason.strip())
            whys = []
            # VOAs that a stored relation calls different are never merged here: the relation is a record and would have
            # to be withdrawn first, by a person
            if rc0.execute("SELECT 1 FROM vector_relation vr JOIN vector_relation_member a ON a.relation_id = vr.id AND a.voa_id = ? "
                           "JOIN vector_relation_member b ON b.relation_id = vr.id AND b.voa_id = ? WHERE vr.status = 'different'",
                           (st["keep"]["id"], m["id"])).fetchone():
                whys.append(f"{st['keep']['label']} and {m['label']} are recorded as different VOAs (vector_relation)")
            if not m["how"]["how"]:
                whys.append(f"nothing says how {m['label']} is one VOA with {st['keep']['label']}: not merged (an empty `how` is no decision)")
            # invariants with different values: a conflict, said here instead of stopping the whole run
            for kind, value in rc0.execute("SELECT kind, value FROM voa_invariant WHERE voa_id = ?", (m["id"],)).fetchall():
                have = rc0.execute("SELECT value FROM voa_invariant WHERE voa_id = ? AND kind = ?", (st["keep"]["id"], kind)).fetchone()
                if have and have[0] != value:
                    whys.append(f"{m['label']} and {st['keep']['label']} have different invariants of kind {kind}: {value} and {have[0]}")
            if whys:
                st["mergeable"] = False
                st["why"] = "; ".join(([st["why"]] if st.get("why") else []) + whys)
    rc0.close()
    chosen = [st for st in plan["sets"] if st["mergeable"]]
    left = [st for st in plan["sets"] if not st["mergeable"]]
    short = lambda st: {"vector": st["vector"], "keep": st["keep"]["label"], "name": st["keep"]["name"],
                        "merge": [{"label": m["label"], "name": m["name"], "how": m["how"]["how"] or None,
                                   **{k: m["how"][k] for k in ("from_name", "with_name", "identities", "reason") if m["how"].get(k)}}
                                  for m in st["merge"]],
                        "characters": st["characters"], **({"by_decision": args.reason} if st.get("pair") else {}),
                        **({"why": st["why"]} if st.get("why") else {})}
    report = {"started": dt.datetime.now().isoformat(timespec="seconds"), "rcft": args.rcft, "depth": plan["depth"], "sets": len(plan["sets"]),
              "merged": [short(st) for st in chosen], "not_merged": [short(st) for st in left], "dry_run": args.dry_run}
    if args.dry_run or not chosen:
        print(json.dumps(report, indent=1))
        return 0
    rc = sqlite3.connect(args.rcft)
    rc.execute("PRAGMA foreign_keys = ON")
    ar = sqlite3.connect(args.archive)
    ts = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    if not args.no_backup:
        report["backups"] = local_copy(dbdir, {"rcft": rc, "archive": ar}, "pre-twice")
    before = voa_state(rc)
    n_voa = rc.execute("SELECT COUNT(*) FROM voa").fetchone()[0]
    now = int(time.time())
    retired = []
    with rc:
        for st in chosen:
            for m in st["merge"]:
                h = m["how"]
                why = (f"one VOA with {st['keep']['label']} by {h['how']} ({h['reason']})" if h["how"] in ("theorem", "decision") else
                       f"one VOA with {st['keep']['label']} by the proven identities {', '.join(h.get('identities', []))}" if h["how"] == "identity" else
                       f"one construction with {st['keep']['label']} (equal forms by construction)")
                retired.append(merge_voas(rc, args.rcft, st["keep"]["id"], m["id"], h,
                                          f"{why}; {h['from_name']} = {h['with_name']}; equal characters through {plan['depth']} coefficients; "
                                          f"its constructions are constructions of {st['keep']['label']}"))
        report["names"] = apply_names(rc, args.rcft)  # only what the merge forces: a discriminator no longer needed
        problems = state_problems(before, voa_state(rc))
        if rc.execute("SELECT COUNT(*) FROM voa").fetchone()[0] != n_voa - len(retired):
            problems.append("the number of VOAs is not the old one minus the merged ones")
        fk = rc.execute("PRAGMA foreign_key_check").fetchall()
        if fk:
            problems.append(f"foreign_key_check: {fk[:3]}")
        if problems:
            raise RuntimeError("the merge of VOAs is rolled back: " + "; ".join(problems))
        rc.execute("INSERT OR REPLACE INTO meta (key, value) VALUES ('updated_at', ?)", (dt.datetime.now().isoformat(timespec="seconds"),))
    integrity = rc.execute("PRAGMA integrity_check").fetchone()[0]
    removed = {k: [x for r in retired for x in r.get(k, [])] for k in ("links_dropped", "relations_removed", "invariants_equal_and_dropped")}
    with ar:  # after rcft.db is committed; what the merge removed from rcft.db is kept here in full (merge_log.deleted)
        ar.execute("INSERT INTO merge_log (started_at, finished_at, host, snapshot, added, updated, deleted, notes) VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                   (now, int(time.time()), args.host, "stored-twice", dumps({}), dumps({}),
                    dumps({"voas": len(retired), "voa_rows": [r["voa_row_removed"] for r in retired], **{k: v for k, v in removed.items() if v}}),
                    dumps({"retired_labels": len(retired), "not_merged": len(left), "renamed": len(report["names"]["renamed"])})))
    report.update({"retired": retired, "voas_before": n_voa, "voas_after": n_voa - len(retired), "integrity_check": integrity,
                   "renamed": report["names"]["renamed"], "updated_at": rc.execute("SELECT value FROM meta WHERE key = 'updated_at'").fetchone()[0],
                   "schema_version": rc.execute("SELECT value FROM meta WHERE key = 'schema_version'").fetchone()[0],
                   "same_characters": same_characters_report(args)})
    report["names"] = {k: (v if k != "renamed" else len(v)) for k, v in report["names"].items()}
    out = dbdir / "merge-reports"
    out.mkdir(parents=True, exist_ok=True)
    (out / f"{ts}-stored-twice.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1))
    return 0 if integrity == "ok" else 1


def record_decisions(args, dbdir):
    """--record-decisions (rcft.db 8): bring the tables in line with what is recorded, in one transaction.
    1. The record (data/voa/same-characters.json built into voa-admin, or --decisions FILE) and the identities of the
       database against the tables (`voa-admin rcft decide --record`), for EVERY vector with several VOAs, with or
       without an entry in the record: stored VOAs that the record, a construction form or an identity calls one VOA
       are merged (merge_voas, with the link between the two constructions that say so); the relations and invariants
       the tables lack are written. An invariant the tables hold with another value is a conflict: nothing of that
       vector is written, it is reported, and the run exits 1 (the record can name the stored value it corrects).
    2. Every pending construction is asked again (`voa-admin rcft decide`): one VOA with a VOA of its vector -> a
       further construction of it; recorded as different from every VOA there -> a new VOA with its relations; else it
       stays pending.
    3. The chain of every VOA with several constructions is computed again (`voa-admin rcft chain`): after an identity
       was recorded, a construction that was its VOA by a decision can be it by the identity. Every row that changes
       is reported with what it said before, and a recorded link that no row holds any more in full.
    A record that does not hold (a V_1 that is not the stored construction's, ...) writes nothing for its vector."""
    ensure_dbs(args)
    cmd = [str(VOA_ADMIN), "rcft", "decide", "--rcft", args.rcft, "--record"] + ([args.decisions] if args.decisions else [])
    r = subprocess.run(cmd, text=True, capture_output=True)
    try:
        plan = json.loads(r.stdout)
    except ValueError:
        sys.exit(f"voa-admin rcft decide --record failed: {r.stderr[-800:]}")
    rc = sqlite3.connect(args.rcft)
    rc.execute("PRAGMA foreign_keys = ON")
    report = {"started": dt.datetime.now().isoformat(timespec="seconds"), "rcft": args.rcft, "decisions": plan["decisions"], "dry_run": args.dry_run,
              "record": {"to_write": plan["to_write"], "problems": plan["problems"], "vectors_looked_at": plan.get("vectors_looked_at"),
                         "vectors": plan["vectors"]},
              "added": {}, "merged": [], "pending": {"before": rc.execute("SELECT COUNT(*) FROM pending_construction").fetchone()[0]}}
    pend = rc.execute("SELECT p.content_key, p.vector_id, p.spec, p.name, p.name_tex, p.family, p.row_map, p.source, cv.label, cv.content_key, cs.c "
                      "FROM pending_construction p JOIN character_vector cv ON cv.id = p.vector_id JOIN character_space cs ON cs.id = cv.space_id "
                      "ORDER BY p.vector_id, p.content_key").fetchall()
    ts = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    if not args.dry_run and not args.no_backup:
        report["backups"] = local_copy(dbdir, {"rcft": rc}, "pre-record")
    before = voa_state(rc)
    placed = []
    try:
        with rc:
            for e in plan["vectors"]:
                if e.get("problems"):
                    continue  # a record that does not hold decides nothing
                if e.get("invariant_conflicts"):  # never overwritten: nothing of this vector is written
                    report.setdefault("invariant_conflicts", []).append({"vector": e["vector"], "conflicts": e["invariant_conflicts"]})
                    continue
                (vec,) = rc.execute("SELECT id FROM character_vector WHERE content_key = ?", (e["vector_key"],)).fetchone()
                ids = lambda: {l: i for i, l in rc.execute("SELECT DISTINCT v.id, v.label FROM realization r JOIN construction c ON c.id = r.construction_id "
                                                           "JOIN voa v ON v.id = c.voa_id WHERE r.vector_id = ?", (vec,))}
                merged_here = {}
                for m in e["merge"]:
                    h = m["how"]
                    here = ids()
                    why_not = None
                    if not h["how"]:
                        why_not = "nothing says how they are one VOA"
                    elif rc.execute("SELECT 1 FROM vector_relation vr JOIN vector_relation_member a ON a.relation_id = vr.id AND a.voa_id = ? "
                                    "JOIN vector_relation_member b ON b.relation_id = vr.id AND b.voa_id = ? WHERE vr.status = 'different'",
                                    (here[m["keep"]], here[m["merge"]])).fetchone():
                        why_not = f"{m['keep']} and {m['merge']} are recorded as different VOAs (vector_relation): remove that relation first if it is wrong"
                    else:
                        for kind, value in rc.execute("SELECT kind, value FROM voa_invariant WHERE voa_id = ?", (here[m["merge"]],)).fetchall():
                            have = rc.execute("SELECT value FROM voa_invariant WHERE voa_id = ? AND kind = ?", (here[m["keep"]], kind)).fetchone()
                            if have and have[0] != value:
                                why_not = f"{m['merge']} and {m['keep']} have different invariants of kind {kind}: {value} and {have[0]}"
                    if why_not:
                        report.setdefault("not_merged", []).append(dict(m, vector=e["vector"], why=why_not))
                        continue
                    reason = h.get("reason")
                    by = (f"{h['how']}: {reason}" if reason else f"the proven identities {', '.join(h.get('identities', []))}" if h["how"] == "identity"
                          else "one construction")
                    report["merged"].append(merge_voas(rc, args.rcft, here[m["keep"]], here[m["merge"]], h,
                                                       f"one VOA with {m['keep']} ({by}; {h['from_name']} = {h['with_name']}); its "
                                                       f"constructions are constructions of {m['keep']}"))
                    merged_here[m["merge"]] = m["keep"]
                here = ids()
                token = {**here, **{l: here[k] for l, k in merged_here.items() if k in here}}
                n, n_inv = write_relations(rc, vec, {"relations": [r_ for r_ in e["relations"] if all(m_ in token for m_ in r_["members"])],
                                                     "invariants": [i for i in e["invariants"] if i["voa"] in token]}, token, report)
                report["added"]["relations"] = report["added"].get("relations", 0) + n
                report["added"]["invariants"] = report["added"].get("invariants", 0) + n_inv
            # the pending constructions, asked again with what is recorded now
            cons = Constructions(rc, [{"content_key": p[0], "construction": json.loads(p[2])} for p in pend], args.rcft)
            occupied = Occupied(rc, args)
            saved, args.accept_on_occupied = args.accept_on_occupied, False  # a pending one is placed by a record only
            for key, vec, spec, name, tex, fam, rm, source, vlabel, vkey, c in pend:
                voa = {"content_key": key, "construction": json.loads(spec), "name": name, "name_tex": tex, "family": fam, "row_map": json.loads(rm)}
                act, detail = landing(cons, occupied, vec, vkey, vlabel, voa, {"source": source})
                if act in ("attach", "new", "realize"):
                    place(rc, cons, occupied, vec, vkey, vlabel, c, voa, {"source": source}, report)
                    placed.append({"vector": vlabel, "name": name, "content_key": key, "as": act,
                                   **({"voa": detail["as"], "how": detail["how"]} if act == "attach" else {})})
                elif act == "blocked":
                    report.setdefault("blocked", []).append({"vector": vlabel, "name": name, "why": detail})
            args.accept_on_occupied = saved
            # the chain of every VOA with several constructions, from what is known now
            restate_voas(rc, args.rcft, [v for (v,) in rc.execute("SELECT voa_id FROM construction GROUP BY voa_id HAVING COUNT(*) > 1")], report)
            report["names"] = apply_names(rc, args.rcft)
            problems = state_problems(before, voa_state_without_new(rc, before))
            fk = rc.execute("PRAGMA foreign_key_check").fetchall()
            if fk:
                problems.append(f"foreign_key_check: {fk[:3]}")
            if problems:
                raise RuntimeError("--record-decisions is rolled back: " + "; ".join(problems))
            wrote = bool(report["merged"] or placed or report["added"].get("relations") or report["added"].get("invariants")
                         or report.get("restated") or report.get("invariants_replaced")
                         or report["names"]["renamed"] or report["names"]["current_groups_set"] or report["names"]["pending_renamed"])
            report["placed"] = placed
            report["pending"]["after"] = rc.execute("SELECT COUNT(*) FROM pending_construction").fetchone()[0]
            report["occupied_vectors"] = occupied.report()
            if args.dry_run:
                raise _DryRun()
            if wrote:
                rc.execute("INSERT OR REPLACE INTO meta (key, value) VALUES ('updated_at', ?)", (dt.datetime.now().isoformat(timespec="seconds"),))
    except _DryRun:
        pass
    report["names"] = {k: (v if k != "renamed" else len(v)) for k, v in report.get("names", {}).items()}
    if not args.dry_run:
        # what this run removed from rcft.db (rows of a merged VOA, relations, recorded links no row holds any more) is
        # kept in archive.db in full (merge_log.deleted), after the commit of rcft.db
        removed = {"voa_rows": [m["voa_row_removed"] for m in report["merged"]],
                   **{k: [x for m in report["merged"] for x in m.get(k, [])] for k in ("links_dropped", "relations_removed", "invariants_equal_and_dropped")},
                   **{k: report[k] for k in ("relations_replaced", "invariants_replaced", "pending_placed") if report.get(k)}}
        removed["links_dropped"] = removed.get("links_dropped", []) + report.get("links_dropped", [])
        removed = {k: v for k, v in removed.items() if v}
        if removed or report["merged"] or placed:
            ar = sqlite3.connect(args.archive)
            with ar:
                ar.execute("INSERT INTO merge_log (started_at, finished_at, host, snapshot, added, updated, deleted, notes) VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                           (int(time.time()), int(time.time()), args.host, "record-decisions", dumps(report["added"]),
                            dumps({"voas_merged": len(report["merged"]), "restated": len(report.get("restated", []))}), dumps(removed),
                            dumps({"placed": len(placed), "decisions": plan["decisions"]})))
            ar.close()
        report["same_characters"] = same_characters_report(args)
        out = dbdir / "merge-reports"
        out.mkdir(parents=True, exist_ok=True)
        (out / f"{ts}-record-decisions.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1))
    return 1 if report.get("invariant_conflicts") else 0


class _DryRun(Exception):
    """raised inside a transaction to roll a trial back"""


def voa_state_without_new(rc, before):
    """voa_state restricted to what existed before: an operation may add constructions and realizations, never change
    or lose one"""
    st = voa_state(rc)
    old_ids = {r[0] for r in before["constructions"]}
    st["constructions"] = [r for r in st["constructions"] if r[0] in old_ids]
    old_real = {(r[0], r[1]) for r in before["realizations"]}
    st["realizations"] = [r for r in st["realizations"] if (r[0], r[1]) in old_real]
    return st


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--snapshot", nargs="*", default=[], help="snapshots of bootstrap_data.db (scripts/snapshot-db.py)")
    ap.add_argument("--seed-plan", nargs="*", default=[], help="plans of scripts/seed-known-voas.py (the known VOAs)")
    ap.add_argument("--rcft", default="db/rcft.db")
    ap.add_argument("--archive", default="db/archive.db")
    ap.add_argument("--candidates", default=None, help="candidates.db (default: next to rcft.db)")
    ap.add_argument("--catalogue", default=None, help="catalogue.db (default: db/catalogue/current.db, else the newest)")
    ap.add_argument("--mtc", default="db/mtc.json")
    ap.add_argument("--host", default="local", help="the name the provenance records for the machine of the snapshots")
    ap.add_argument("--depth", default="30")
    ap.add_argument("--allow-delete", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--no-backup", action="store_true", help="no copies of the databases in <db dir>/backups/ before a write")
    ap.add_argument("--rename-voas", action="store_true",
                    help="only: every construction's name, TeX form, family and whole current group from its spec")
    ap.add_argument("--record-decisions", action="store_true",
                    help="only: write what the record (data/voa/same-characters.json, --decisions) and the identities say into the "
                         "tables: relations, invariants, merges of VOAs that are one, and the pending constructions they place")
    ap.add_argument("--primary", nargs="+", action="extend", default=[], metavar="VOA=KEY",
                    help="only: the primary (shown) construction of a VOA becomes its construction with this content key (a prefix "
                         "is enough); one UPDATE and the name pass")
    ap.add_argument("--exotic-references", action="store_true",
                    help="only: the reference of every VOA of kind exotic from data/charlib/exotic.json")
    ap.add_argument("--merge-stored-twice", action="store_true",
                    help="only: the VOAs of one vector that are one VOA by construction or by a proven identity become one VOA "
                         "(voa-admin rcft twice has the proof of each set)")
    ap.add_argument("--also", nargs="+", action="extend", default=[], metavar="KEEP=MERGE",
                    help="with --merge-stored-twice: merge these two VOAs of one vector too, by a person's decision (--reason)")
    ap.add_argument("--reason", default="", help="with --also: why the two are one VOA (recorded with the construction); with "
                                                 "--accept-on-occupied: why the constructions are stored as new VOAs")
    ap.add_argument("--decisions", default="", help="the recorded decisions on vectors with several VOAs (default: the file built "
                                                    "into voa-admin, data/voa/same-characters.json)")
    ap.add_argument("--accept-on-occupied", action="store_true",
                    help="store the constructions that arrive on a vector that already carries a VOA, and that nothing records as "
                         "the same or as different, as new VOAs (needs --reason; without it they are pending and not stored)")
    ap.add_argument("--charlib-cache", default="db/charlib-cache",
                    help="charlib build cache for the identification rebuilds ('' = off)")
    ap.add_argument("--skip-target", nargs="+", action="extend", default=[], help="targets <atlas id>@<c> left out of the merge")
    ap.add_argument("--skip-file", nargs="+", action="extend", default=[], help="files of targets left out, one <atlas id>@<c> a line")
    ap.add_argument("--plan-tag", default="", help="the plan is <snapshot>.plan.<TAG>.json: one plan per piece when a "
                                                   "snapshot is merged in pieces (each piece skips the targets of the others)")
    ap.add_argument("--check-jobs", type=int, default=1, help="processes for the exact check of the snapshots (the plan is the same)")
    ap.add_argument("--reuse-plan", action="store_true",
                    help="take <snapshot>.plan.json if it was made from the same snapshot, checker, catalogue, depth and skipped targets")
    args = ap.parse_args()
    only = args.merge_stored_twice or args.record_decisions or args.primary or args.exotic_references or args.rename_voas
    if not only and not args.snapshot and not args.seed_plan:
        ap.error("nothing to merge: give --snapshot FILE ... and/or --seed-plan FILE ...")
    if args.accept_on_occupied and not args.reason.strip():
        sys.exit("--accept-on-occupied needs --reason: why these constructions are VOAs of their own")
    for f in args.skip_file:
        args.skip_target += [t for t in pathlib.Path(f).read_text().split() if t not in args.skip_target]
    if args.candidates is None:
        args.candidates = str(pathlib.Path(args.rcft).resolve().parent / "candidates.db")
    store = Store(args.candidates)
    if args.catalogue is None:
        c = default_catalogue()
        args.catalogue = str(c) if c else None
    dbdir = pathlib.Path(args.rcft).resolve().parent  # the lock, backups and reports live next to rcft.db
    dbdir.mkdir(parents=True, exist_ok=True)
    lock = open(dbdir / ".merge.lock", "w")  # two runs of this script never write the databases at once
    fcntl.flock(lock, fcntl.LOCK_EX)
    started = int(time.time())
    if args.merge_stored_twice:
        return merge_stored_twice(args, dbdir)
    if args.record_decisions:
        return record_decisions(args, dbdir)
    if args.primary:
        # the primary construction of a VOA is the one shown (name, family; the view voa_shown). It is a choice of display
        # and changes nothing else: the defining construction, the label and every row stay.
        ensure_dbs(args)
        rc = sqlite3.connect(args.rcft)
        rc.execute("PRAGMA foreign_keys = ON")
        changes = []
        for item in args.primary:
            label, sep, key = item.partition("=")
            if not sep or not key:
                sys.exit(f"--primary {item}: VOA=KEY is wanted (a VOA label and a content key of one of its constructions)")
            key = key.strip().lower()
            if not re.fullmatch(r"[0-9a-f]{1,64}", key):  # never a pattern: '%' and '_' are no wildcards here
                sys.exit(f"--primary {item}: KEY is a content key (64 hex digits) or its first digits")
            got = rc.execute("SELECT c.id, c.name, v.id, v.primary_construction FROM construction c JOIN voa v ON v.id = c.voa_id "
                             "WHERE v.label = ? AND substr(c.content_key, 1, ?) = ?", (label, len(key), key)).fetchall()
            if len(got) != 1:
                sys.exit(f"--primary {item}: {len(got)} constructions of {label} have a content key that starts so")
            if got[0][0] != got[0][3]:
                changes.append({"voa": label, "primary": got[0][1], "construction_id": got[0][0], "voa_id": got[0][2]})
        if changes and not args.dry_run:
            if not args.no_backup:
                local_copy(dbdir, {"rcft": rc}, "pre-primary")
            with rc:
                for ch in changes:
                    rc.execute("UPDATE voa SET primary_construction = ? WHERE id = ?", (ch["construction_id"], ch["voa_id"]))
                names = apply_names(rc, args.rcft)
                rc.execute("INSERT OR REPLACE INTO meta (key, value) VALUES ('updated_at', ?)", (dt.datetime.now().isoformat(timespec="seconds"),))
        else:
            names = None
        print(json.dumps({"changed": [{k: v for k, v in ch.items() if not k.endswith("_id")} for ch in changes], "dry_run": args.dry_run,
                          **({"renamed": names["renamed"]} if names else {})}, indent=1))
        return 0
    if args.exotic_references:  # the reference of an exotic VOA is its entry's (the status of the theorem it rests on)
        ensure_dbs(args)
        entries = {e["id"]: e for e in json.loads((ROOT / "data" / "charlib" / "exotic.json").read_text())["entries"]}
        rc = sqlite3.connect(args.rcft)
        changes = []
        # rcft.db 8: the reference of a VOA is that of its defining construction when that one is an exotic entry
        for vid, label, cons, ref in rc.execute("SELECT v.id, v.label, c.spec, v.reference FROM voa v JOIN construction c "
                                                "ON c.voa_id = v.id AND c.how = 'defining'").fetchall():
            spec = json.loads(cons)
            if spec.get("kind") != "exotic":
                continue
            new = entries[spec["id"]]["reference"]
            if new != ref:
                changes.append({"label": label, "id": spec["id"], "old": ref, "new": new, "voa_id": vid})
        if not args.dry_run and changes:
            if not args.no_backup:
                local_copy(dbdir, {"rcft": rc}, "pre-references")
            with rc:
                for ch in changes:
                    rc.execute("UPDATE voa SET reference = ? WHERE id = ?", (ch["new"], ch["voa_id"]))
                rc.execute("INSERT OR REPLACE INTO meta (key, value) VALUES ('updated_at', ?)", (dt.datetime.now().isoformat(timespec="seconds"),))
        print(json.dumps({"changed": [{k: v for k, v in ch.items() if k != "voa_id"} for ch in changes], "dry_run": args.dry_run}, indent=1))
        return 0
    if args.rename_voas:
        ensure_dbs(args)
        rc = sqlite3.connect(args.rcft)
        rc.execute("PRAGMA foreign_keys = ON")
        if args.dry_run:
            rep_ = apply_names(rc, args.rcft)
            rc.rollback()
        else:
            if not args.no_backup:
                local_copy(dbdir, {"rcft": rc}, "pre-rename")
            with rc:
                rep_ = apply_names(rc, args.rcft)
                if rep_["renamed"] or rep_["current_groups_set"] or rep_["pending_renamed"]:
                    rc.execute("INSERT OR REPLACE INTO meta (key, value) VALUES ('updated_at', ?)", (dt.datetime.now().isoformat(timespec="seconds"),))
        print(json.dumps(dict(rep_, dry_run=args.dry_run, n_renamed=len(rep_["renamed"])), indent=1))
        return 0
    snaps = [pathlib.Path(s).resolve() for s in args.snapshot]
    omitted = {}  # snapshot -> {result id: its omitted_vectors entry}
    for sn in snaps:  # a snapshot without the vectors of its parked results (scripts/snapshot-db.py --without-parked)
        # names them: their result rows have no vector rows there and must never be read as spaces without a candidate;
        # the checker makes them counted results (below: refused unless the plan counts exactly these candidates)
        q = sqlite3.connect(f"file:{sn}?mode=ro", uri=True)
        row = q.execute("SELECT value FROM meta WHERE key = 'omitted_vectors'").fetchone()
        q.close()
        omitted[str(sn)] = {o["result_id"]: o for o in (json.loads(row[0]) if row else [])}
        for o in omitted[str(sn)].values():
            print(f"{pathlib.Path(sn).name}: {o['atlas_id']}@{o['c']} is counted ({o['vectors']} candidates, its vectors not in the snapshot)",
                  file=sys.stderr)
    report = {"started": dt.datetime.now().isoformat(timespec="seconds"), "snapshots": [str(s) for s in snaps],
              "catalogue": args.catalogue, "import": ensure_dbs(args), "merged": [], "blocked": [], "conflicts": [],
              "refused_deletions": [], "added": {"spaces": 0, "vectors": 0, "voas": 0, "constructions": 0, "realizations": 0, "excluded": 0,
                                                 "certificates": 0}, "updated": {"identified": 0}, "deleted": {"vectors": 0}}
    plans = [(s, args.host, plan_of(s, args)) for s in snaps]
    for f in args.seed_plan:  # the known VOAs: merged like a bootstrap's results, with their own completeness and statuses
        plans.append((pathlib.Path(f).resolve(), "seed", json.loads(pathlib.Path(f).read_text())))
    report["snapshots"] = [str(s) for s, _, _ in plans]
    report["skipped"] = [dict(x, host=host) for _, host, plan in plans for x in plan.get("skipped", [])]
    for snap, host, plan in plans:  # an omitted result merges only as counted, with the snapshot's own count
        om = omitted.get(str(snap), {})
        for res in plan["results"]:
            o = om.get(res["result_id"])
            if o is None and not is_counted(res):
                continue
            if o is None or res.get("counted") != o["vectors"] or res.get("vectors"):
                res["mergeable"] = False
                res["blocked"] = list(res.get("blocked", [])) + [
                    "the snapshot omits the vectors of this result but the plan does not count them (an older checker?)"
                    if o is not None else "the plan counts this result but the snapshot does not omit its vectors"]
    report["counted"] = []

    rc = sqlite3.connect(args.rcft)
    rc.execute("PRAGMA foreign_keys = ON")
    ar = sqlite3.connect(args.archive)

    # ---- which stored construction, and so which VOA, each construction of the plans is (rcft.db 8)
    constructions = Constructions(rc, [voa for _, _, plan in plans for res in plan["results"] for v in res.get("vectors", []) for voa in voas_of(v)],
                         args.rcft)

    # ---- several VOAs on one vector: what is recorded about every construction that arrives on an occupied vector
    # (a first pass over the vectors rcft.db already holds, so that a trial merge reports them; the write below asks
    # again for the vectors and VOAs this merge adds)
    occupied = Occupied(rc, args)
    old_alternatives = 0
    for snap, host, plan in plans:
        for res in plan["results"]:
            if not res.get("mergeable"):
                continue
            for v in res.get("vectors", []):
                old_alternatives += len(v.get("alternatives", []))
                if v["verdict"] != "consistent" or not voas_of(v):
                    continue
                got = rc.execute("SELECT id, label FROM character_vector WHERE content_key = ?", (v["content_key"],)).fetchone()
                if not got:
                    continue
                for voa in voas_of(v):
                    landing(constructions, occupied, got[0], v["content_key"], got[1], voa,
                            {"atlas_id": res["atlas_id"], "c": res["c"], "host": host, "method": res["method"]})
    if old_alternatives:  # a seed plan of an older voa-admin: "first wins" per vector, the rest called the same VOA
        report["old_seed_alternatives_ignored"] = old_alternatives
        print(f"warning: {old_alternatives} 'alternatives' of an older seed plan are ignored (they were called the same VOA "
              "without a reason); make the seed plan again", file=sys.stderr)

    # ---- group the mergeable results by space; agreement across snapshots and methods
    by_space = {}
    for snap, host, plan in plans:
        for res in plan["results"]:
            if not res["mergeable"]:
                report["blocked"].append({"host": host, "atlas_id": res["atlas_id"], "c": res["c"], "method": res["method"],
                                          "result_id": res["result_id"], "why": res["blocked"]})
                continue
            by_space.setdefault((res["space"]["content_key"], res["method"] == "seed"), []).append((snap, host, plan, res))
    merges, archive_only = [], []  # archive_only: already merged; its archive rows are re-inserted (no-ops if present)
    combined = {}  # (space key, is seed) -> the results of the space as one (combine_results)
    # bootstrap results first, then the seeds of the same space; a seed is never compared with a bootstrap's vector set
    for (key, is_seed), items in sorted(by_space.items(), key=lambda kv: kv[0][1]):
        ref = items[0][3]
        sig = lambda r: (canonical(r["space"]["lambda"]), canonical(r["space"]["chi"]), canonical(r["space"]["resonant"]), consistent_set(r),
                         r.get("counted"))
        # the space's data: every result must agree with the first (seeds too); the vector sets and the counts: the
        # bootstrap results only (a seed lists the vectors of its theories, not the space's candidates)
        bad = [it for it in items[1:] if sig(it[3])[:3] != sig(ref)[:3] or (not is_seed and sig(it[3]) != sig(ref))]
        if bad:
            report["conflicts"].append({"space_key": key, "atlas_id": ref["atlas_id"], "c": ref["c"],
                                        "hosts": sorted({it[1] for it in items}), "detail": "the results of this space disagree"})
            continue
        # ONE result for the space: every vector and every construction of every result (never the first result as a
        # stand-in for the others: another result's different construction for a vector is placed like any other)
        ref = combined[(key, is_seed)] = combine_results(items, report)
        row = rc.execute("SELECT id, lambda, chi FROM character_space WHERE content_key = ?", (key,)).fetchone()
        if row and (canonical(json.loads(row[1])) != sig(ref)[0] or canonical(json.loads(row[2])) != sig(ref)[1]):
            report["conflicts"].append({"space_key": key, "atlas_id": ref["atlas_id"], "c": ref["c"], "hosts": sorted({it[1] for it in items}),
                                        "detail": "(Lambda, chi) differ from the merged space"})
            continue
        md = rc.execute("SELECT id, label FROM modular_data WHERE content_key = ?", (ref["md_key"],)).fetchone()
        if not md:
            report["blocked"].append({"host": items[0][1], "atlas_id": ref["atlas_id"], "c": ref["c"], "method": ref["method"],
                                      "result_id": ref["result_id"], "why": ["the datum is not in rcft.db"]})
            continue
        if row and not is_seed and not is_counted(ref):
            # a counted result has no vector set: it deletes nothing
            have = set(store.keys(key)) | {k for (k,) in rc.execute("SELECT content_key FROM character_vector WHERE space_id = ?", (row[0],))}
            gone = sorted(have - set(consistent_set(ref)))
            if gone and not args.allow_delete:
                report["refused_deletions"].append({"space_key": key, "atlas_id": ref["atlas_id"], "c": ref["c"], "vectors": gone})
                continue
        bad_alias = alias_problems(rc, ref, constructions, occupied)
        if bad_alias:
            report["blocked"].append({"host": items[0][1], "atlas_id": ref["atlas_id"], "c": ref["c"], "method": ref["method"],
                                      "result_id": ref["result_id"], "why": bad_alias})
            continue
        if not row or needs_write(rc, row[0], ref, args.allow_delete, constructions, store, occupied):
            merges.append((key, md, items, ref))
        else:
            report["unchanged"] = report.get("unchanged", 0) + 1
            archive_only.append((key, md, items, ref))

    if args.dry_run:
        report["would_merge"] = [dict({"space_key": k, "atlas_id": r["atlas_id"], "c": r["c"]},
                                      **({"counted": r["counted"]} if is_counted(r) else {})) for k, _, it, r in merges]
        report["occupied_vectors"] = occupied.report()  # of the vectors rcft.db holds now; the write may find more
        print(json.dumps(report, indent=1))
        return 0

    # ---- local copies before any write
    if (merges or report["conflicts"]) and not args.no_backup:
        report["backups"] = local_copy(dbdir, {"rcft": rc, "archive": ar}, "pre-merge")

    now = int(time.time())
    # ---- rcft.db: one transaction, and the FIRST thing written. Everything that the rules of rcft.db can refuse (a
    # trigger, a foreign key, a construction that cannot be placed, an invariant that differs, a chain that does not
    # close) is refused here, before a byte goes to archive.db or candidates.db; the transaction stays open while
    # those two are written and is committed last. Order of the writes of a merge:
    #   1. rcft.db: spaces, vectors, VOAs, constructions, relations, pending rows, the chains, the names;
    #      foreign_key_check (not committed);
    #   2. archive.db: conflicts, certificates, excluded sets;   3. candidates.db: the candidate sets;
    #   4. rcft.db: the counts of the candidate sets, updated_at; COMMIT;
    #   5. archive.db: provenance, the merge log (with every row this merge removed, in full), watermarks.
    # A failure in 1 leaves all three files as they were. A failure in 2-4 rolls rcft.db back; what 2 and 3 wrote is
    # keyed by content and written again as it is by the rerun.
    prov = []
    space_ids = {}
    other_groups = []  # every vector whose identification has other groups, with all of them (the report: below)
    with rc:
        for key, md, items, res in merges:
            host = items[0][1]
            sp = res["space"]
            row = rc.execute("SELECT id, label FROM character_space WHERE content_key = ?", (key,)).fetchone()
            if not row:
                label = f"{md[1]}.{c_slug(res['c'])}"
                comp = new_completeness(None, res)
                rc.execute("INSERT INTO character_space (label, content_key, md_id, c, lambda, chi, resonant, a_to_p, principal, completeness, "
                           "candidate_count, candidate_state) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                           (label, key, md[0], res["c"], dumps(sp["lambda"]), dumps(sp["chi"]), dumps(sp["resonant"]), dumps(sp["a_to_p"]),
                            dumps(sp["principal"]), comp, new_candidate_count(None, None, res), new_candidate_state(comp, True, None)))
                row = (rc.execute("SELECT last_insert_rowid()").fetchone()[0], label)
                report["added"]["spaces"] += 1
                prov.append(("space", key, host, res))
            space_id, space_label = row
            old, old_count, old_state = rc.execute("SELECT completeness, candidate_count, candidate_state FROM character_space "
                                                    "WHERE id = ?", (space_id,)).fetchone()
            if new_completeness(old, res) != old or new_candidate_count(old, old_count, res) != old_count:
                # one statement: the table's CHECK wants a count (or 'pending') on every counted space
                comp, cnt = new_completeness(old, res), new_candidate_count(old, old_count, res)
                rc.execute("UPDATE character_space SET completeness = ?, candidate_count = ?, candidate_state = ? WHERE id = ?",
                           (comp, cnt, new_candidate_state(comp, cnt != old_count, old_state), space_id))
                if new_completeness(old, res) != old:
                    report["updated"]["completeness"] = report["updated"].get("completeness", 0) + 1
            if is_counted(res):
                report["counted"].append({"label": space_label, "atlas_id": res["atlas_id"], "c": res["c"], "candidates": res["counted"],
                                          "completeness": new_completeness(old, res), "host": host, "result_id": res["result_id"]})
            cons = [v for v in res["vectors"] if v["verdict"] == "consistent"]
            keys = {v["content_key"] for v in cons}
            if args.allow_delete and res["method"] != "seed" and not is_counted(res):
                # schema 7: the candidate set was replaced above; rows of identified vectors not in the result go here
                for (vid, vkey, vlabel) in rc.execute("SELECT id, content_key, label FROM character_vector WHERE space_id = ?",
                                                      (space_id,)).fetchall():
                    if vkey not in keys:
                        # rcft.db 8: a VOA of a deleted vector is NOT deleted and not moved: it stays without a vector,
                        # is named in the report, and voa-admin rcft same-characters fails on it until a person decides
                        left = [l for (l,) in rc.execute("SELECT DISTINCT v.label FROM realization r JOIN construction c ON c.id = r.construction_id "
                                                         "JOIN voa v ON v.id = c.voa_id WHERE r.vector_id = ? ORDER BY v.id", (vid,))]
                        if left:
                            report["deleted"].setdefault("voas_left_without_vector", []).append({"vector": vlabel, "voas": left})
                        # every row that goes with the vector, in full (the report, and merge_log.deleted of archive.db):
                        # the realizations with their row maps, the relations with their evidence, the pending rows
                        gone_rows = {
                            "vector": vlabel, "content_key": vkey,
                            "realizations": [{"voa": l, "construction": k, "name": nm, "row_map": json.loads(rm)} for l, k, nm, rm in rc.execute(
                                "SELECT v.label, c.content_key, c.name, r.row_map FROM realization r JOIN construction c ON c.id = r.construction_id "
                                "JOIN voa v ON v.id = c.voa_id WHERE r.vector_id = ? ORDER BY c.id", (vid,))],
                            "relations": [relation_row(rc, rid) for (rid,) in rc.execute(
                                "SELECT id FROM vector_relation WHERE vector_id = ? ORDER BY id", (vid,)).fetchall()],
                            "pending": [dict(zip(("content_key", "spec", "name", "name_tex", "family", "row_map", "first_seen", "source"), p))
                                        for p in rc.execute("SELECT content_key, spec, name, name_tex, family, row_map, first_seen, source "
                                                            "FROM pending_construction WHERE vector_id = ? ORDER BY content_key", (vid,))]}
                        if gone_rows["realizations"] or gone_rows["relations"] or gone_rows["pending"]:
                            report["deleted"].setdefault("rows_of_deleted_vectors", []).append(gone_rows)
                        rc.execute("DELETE FROM vector_relation_member WHERE relation_id IN (SELECT id FROM vector_relation WHERE vector_id = ?)", (vid,))
                        rc.execute("DELETE FROM vector_relation WHERE vector_id = ?", (vid,))
                        rc.execute("DELETE FROM pending_construction WHERE vector_id = ?", (vid,))
                        rc.execute("DELETE FROM realization WHERE vector_id = ?", (vid,))
                        rc.execute("DELETE FROM character_vector WHERE id = ?", (vid,))
                        retire(rc, "vector", vlabel, vkey, None, "not in the consistent set of a later result of its space")
                        report["deleted"]["vectors"] += 1
            n = next_suffix(rc, "character_vector", f"{space_label}.")  # labels are append-only: never reuse one
            # schema 7: only identified and classified vectors are rows (labels in the order of a, after label_high);
            # an open one is a point of the space's candidate set (written above)
            open_keys = []
            for v in sorted(cons, key=lambda v: v["a"]):
                got = rc.execute("SELECT id, status FROM character_vector WHERE content_key = ?", (v["content_key"],)).fetchone()
                if not got and v["status"] == "open":
                    open_keys.append(v["content_key"])
                    continue
                if not got:
                    n += 1
                    rc.execute("INSERT INTO character_vector (label, content_key, space_id, a, status, orbit_size) VALUES (?, ?, ?, ?, ?, ?)",
                               (f"{space_label}.{n}", v["content_key"], space_id, dumps(v["a"]), v["status"], v.get("orbit_size", 1)))
                    got = (rc.execute("SELECT last_insert_rowid()").fetchone()[0], v["status"])
                    report["added"]["vectors"] += 1
                    prov.append(("vector", v["content_key"], host, res))
                elif RANK[v["status"]] > RANK[got[1]]:
                    rc.execute("UPDATE character_vector SET status = ? WHERE id = ?", (v["status"], got[0]))
                    report["updated"][v["status"]] = report["updated"].get(v["status"], 0) + 1
                vlabel = rc.execute("SELECT label FROM character_vector WHERE id = ?", (got[0],)).fetchone()[0]
                if v.get("ident_groups") and v["ident_groups"].get("other"):  # the identification returns groups, not a winner
                    g = v["ident_groups"]
                    other_groups.append({"vector": vlabel, "space": space_label, "voa": (v.get("voa") or {}).get("name"),
                                         "n_matches": g.get("n_matches"), "n_groups": g.get("n_groups"), "truncated": g.get("truncated"),
                                         "host": host, "result_id": res["result_id"], "other": g["other"]})
                elif v.get("ident_groups") and v["ident_groups"].get("n_groups") is None:  # an identification from before the groups
                    report["other_matches_not_known"] = report.get("other_matches_not_known", 0) + 1
                for voa in voas_of(v):
                    # one function decides for the trial pass, needs_write and here (landing): a stored construction
                    # gets its row map; a new one on a free vector is a new VOA; on a vector that carries VOAs it is a
                    # further construction of one of them (with how that is known), a new VOA recorded as different, or
                    # a row of pending_construction. Nothing is decided by the characters, and nothing is dropped.
                    # the result that gave this construction (combine_results: a second host's construction keeps its own)
                    vhost, vres = (items[voa["_from"]][1], items[voa["_from"]][3]) if "_from" in voa else (host, res)
                    act = place(rc, constructions, occupied, got[0], v["content_key"], vlabel, res["c"], voa,
                                {"atlas_id": res["atlas_id"], "c": res["c"], "host": vhost, "method": vres["method"]}, report)
                    if act == "new":
                        prov.append(("voa", voa["content_key"], vhost, vres))
                    elif act == "attach":
                        prov.append(("construction", voa["content_key"], vhost, vres))
            rc.execute("UPDATE character_space SET label_high = MAX(label_high, ?) WHERE id = ?", (n, space_id))
            if open_keys:  # the provenance of the open candidates: one row for the result (archive.db 3, kind 'vectors')
                prov.append(("vectors", hashlib.sha256("".join(sorted(open_keys)).encode()).hexdigest(), host, dict(res, n_vectors=len(open_keys))))
            space_ids[key] = space_id
            report["merged"].append({"space_key": key, "label": space_label, "atlas_id": res["atlas_id"], "c": res["c"],
                                     "hosts": sorted({it[1] for it in items}), "methods": sorted({it[3]["method"] for it in items})})
        if merges:
            # the chain of every VOA that got a further construction (what each construction says about how it is its
            # VOA), then every construction's name from its spec, discriminators over the whole table
            restate_voas(rc, args.rcft, constructions.restate, report)
            report["names"] = apply_names(rc, args.rcft)
        fk = rc.execute("PRAGMA foreign_key_check").fetchall()
        if fk:
            raise RuntimeError(f"the merge is rolled back before archive.db and candidates.db are written: foreign_key_check: {fk[:3]}")

        # ---- archive.db (keyed by content: a rerun after a crash before the commit of rcft.db is harmless)
        excl_todo = []
        with ar:
            for c in report["conflicts"]:  # one open row per (space, detail)
                if not ar.execute("SELECT 1 FROM conflict WHERE content_key = ? AND detail = ? AND resolved_at IS NULL",
                                  (c["space_key"], c["detail"])).fetchone():
                    ar.execute("INSERT INTO conflict (content_key, hosts, detail, seen_at) VALUES (?, ?, ?, ?)",
                               (c["space_key"], dumps(c["hosts"]), c["detail"], now))
            for key, md, items, _ in merges + archive_only:
                for snap, host, plan, res in items:
                    if "xi_certificate" in res:
                        cur = ar.execute("INSERT OR IGNORE INTO xi_certificate (space_key, certificate, rigid, created_at) VALUES (?, ?, ?, ?)",
                                         (key, dumps(res["xi_certificate"]), 1 if res.get("xi_rigid") else 0, now))
                        report["added"]["certificates"] += cur.rowcount
                    # schema 7: one excluded set per (space, test) of the result; not again for the same job (a rerun)
                    job = f"{host}:result/{res['result_id']}"
                    by_test = {}
                    for v in res["vectors"]:
                        if v["verdict"] != "excluded":
                            continue
                        e = v["exclusion"]
                        by_test.setdefault(e["test"], []).append(
                            {"a": v["a"], "reason": e["reason"] or "", "certificate": None if e["certificate"] is None else dumps(e["certificate"]),
                             "algo_version": e["algo_version"], "host": host, "job_ref": job, "excluded_at": now})
                    for test, rows in sorted(by_test.items()):
                        excl_todo.append((key, test, job, rows))

        for key, test, job, rows in excl_todo:
            if ar.execute("SELECT 1 FROM excluded_set WHERE space_key = ? AND test = ? AND job_ref = ?", (key, test, job)).fetchone():
                continue
            admin("blocks", "add-excluded", "--archive", args.archive,
                  input=dumps({"space_key": key, "test": test, "rows": rows, "provenance": {"merge": report["started"], "job_ref": job}}))
            report["added"]["excluded"] += len(rows)

        # ---- candidates.db: the candidate set of each merged space (schema 7). Every consistent vector is a candidate (open
        # or not); without --allow-delete the set grows (union), with it the set is the result's. Written while the
        # transaction of rcft.db is open and before its commit: a rerun after a crash in between finds the points there
        # (the union is idempotent).
        for key, md, items, res in merges:
            if is_counted(res) or res["method"] == "seed" and not any(v["verdict"] == "consistent" for v in res["vectors"]):
                continue
            cons = [v for v in res["vectors"] if v["verdict"] == "consistent"]
            inf = store.info(key)
            replace = args.allow_delete and res["method"] != "seed"
            if not replace and all(store.contains(key, [v["a"] for v in cons])):
                continue  # every vector is a candidate already (a seed of identified vectors, typically): the set is unchanged
            old = {dumps(a): a for a in store.points(key)}
            new_pts = {dumps(v["a"]): (v["a"], v.get("orbit_size", 1)) for v in cons}
            if replace:
                pts = [a for a, _ in new_pts.values()]
                obo = sum(n for _, n in new_pts.values())
            else:
                add = {k: x for k, x in new_pts.items() if k not in old}
                if not add:
                    continue
                pts = list(old.values()) + [a for a, _ in add.values()]
                obo = (inf[2] if inf and inf[2] is not None else len(old)) + sum(n for _, n in add.values())
            if replace and set(new_pts) == set(old):
                continue
            if replace:
                report["deleted"]["candidates"] = report["deleted"].get("candidates", 0) + len(set(old) - set(new_pts))
            store.put(key, pts, obo, inf[0] if inf else "pipeline",
                      {"merge": report["started"], "hosts": sorted({it[1] for it in items}), "results": [it[3]["result_id"] for it in items]})
            report["added"]["candidates"] = report["added"].get("candidates", 0) + len(set(new_pts) - set(old))

        # ---- rcft.db again: the counts of the candidate sets as candidates.db holds them now; then the commit
        for key, md, items, res in merges:
            inf = store.info(key)
            if inf is not None and not is_counted(res):
                rc.execute("UPDATE character_space SET candidate_count = ?, candidate_source = ?, candidate_state = NULL, viable_count = ? "
                           "WHERE id = ? AND completeness != 'counted'", (inf[1], inf[0], store.viable_orbits(key), space_ids[key]))
        if merges:
            rc.execute("INSERT OR REPLACE INTO meta (key, value) VALUES ('updated_at', ?)", (dt.datetime.now().isoformat(timespec="seconds"),))

    # ---- provenance, merge log, watermarks
    with ar:
        versions_of = {}  # per result, one pass over its vectors (B12-00057@16: 41,245 provenance rows, 195,698 vectors)
        for kind, key, host, res in prov:
            versions = versions_of.get(id(res))
            if versions is None:
                versions = {}
                for v in res["vectors"]:
                    for m, x in (v.get("versions") or {}).items():
                        if x is not None:
                            versions[m] = x
                versions[res["method"]] = res["algo_version"]
                if kind == "vectors":
                    versions["n_vectors"] = res["n_vectors"]
                if res["method"] == "seed":  # how the datum was found (rcft.db itself holds only exact data)
                    checks = sorted({x.get("md_check", "") for v in res["vectors"] for x in voas_of(v)} - {""})
                    versions["md_check"] = checks[0] if len(checks) == 1 else checks
                versions_of[id(res)] = versions
            ar.execute("INSERT OR IGNORE INTO provenance (object_kind, content_key, host, job_ref, method, algo_versions, params_hash, "
                       "code_version, merged_at) VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?)",
                       (kind, key, host, f"{host}:result/{res['result_id']}" if host != "seed" else "seed:catalogue", res["method"],
                        dumps(versions), res["params_hash"],
                        next((p["code_version"] for s, h, p in plans if h == host), ""), now))
        # rcft.db 8: a construction that is one VOA with a stored one is a row of `construction` (with how it is known),
        # and one that nothing places a row of pending_construction: neither lives only in this archive any more.
        for snap, host, plan in plans:
            if host != "seed":
                ar.execute("INSERT OR REPLACE INTO meta (key, value) VALUES (?, ?)", (f"watermark:{host}", str(snap)))
        ar.execute("INSERT INTO merge_log (started_at, finished_at, host, snapshot, added, updated, deleted, notes) VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                   (started, int(time.time()), ",".join(sorted({h for _, h, _ in plans})), dumps([str(s) for s in snaps]),
                    dumps(report["added"]), dumps(report["updated"]),
                    # every row this merge removed or replaced in rcft.db, in full (it is in no other place afterwards)
                    dumps({**report["deleted"], **{k: report[k] for k in ("pending_placed", "relations_replaced", "invariants_replaced",
                                                                           "links_dropped", "restated") if report.get(k)}}),
                    dumps({"blocked": len(report["blocked"]), "conflicts": len(report["conflicts"]),
                           "refused_deletions": len(report["refused_deletions"]), "counted": len(report["counted"]),
                           "renamed": len(report.get("names", {}).get("renamed", []))})))
    report["occupied_vectors"] = occupied.report()
    if report["occupied_vectors"]["pending"]:
        print(f"warning: {len(report['occupied_vectors']['pending'])} construction(s) arrived on a vector that already carries a VOA and "
              "are pending (pending_construction): nothing records whether they are one of its VOAs (the report's "
              "occupied_vectors.pending)", file=sys.stderr)
    # the check of schema 8 (one vector per VOA, how every further construction is known, the relations, the pending list)
    report["same_characters"] = same_characters_report(args)
    report["counts"] = json.loads(admin("rcft", "counts", "--rcft", args.rcft))
    if not report["same_characters"].get("ok"):
        print(f"warning: voa-admin rcft same-characters fails ({report['same_characters'].get('n_problems')} problems; vectors without a "
              f"relation: {report['same_characters'].get('undecided', [])[:5]})", file=sys.stderr)
    out = dbdir / "merge-reports"
    out.mkdir(parents=True, exist_ok=True)
    stamp = dt.datetime.now().strftime('%Y%m%d-%H%M%S')
    og = other_groups_report(other_groups, out, stamp)
    if og:
        report["other_groups"] = og
    (out / f"{stamp}.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
