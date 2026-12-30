#!/usr/bin/env python3
"""Merge finished, fully analysed results of the pipeline into rcft.db, candidates.db and archive.db.

    scripts/update-rcft-db.py --snapshot FILE ... [--seed-plan FILE ...] [--allow-delete] [--dry-run] [--no-backup]
        [--rcft db/rcft.db] [--archive db/archive.db] [--candidates <next to rcft.db>] [--catalogue db/catalogue/current.db]
        [--mtc db/mtc.json] [--host local] [--skip-target ATLAS_ID@C ...] [--skip-file FILE ...] [--plan-tag TAG]
        [--charlib-cache db/charlib-cache] [--check-jobs N] [--reuse-plan]
    scripts/update-rcft-db.py --rename-voas [--dry-run]       # every VOA's name from its construction
    scripts/update-rcft-db.py --exotic-references [--dry-run] # the reference of every VOA of kind exotic from its entry

A snapshot is a consistent copy of a bootstrap_data.db (scripts/snapshot-db.py). In order:
1. rcft.db is created if missing; `voa-admin rcft import-mtc` adds every datum of db/mtc.json not yet present
   (append-only labels; idempotent). archive.db and candidates.db are created if missing.
2. `voa-admin rcft check` turns each snapshot into a merge plan (exact: Xi P re-verified, identifications rebuilt
   with row maps, the Xi certificate, the soundness check against catalogue.db); plans are kept next to the snapshot.
3. Checks here: a space merges only if its plan says `mergeable`; every mergeable result of one space (another
   snapshot, another method) must agree on Lambda, chi and the consistent vector set, else it is a conflict (archive.db,
   never merged); a space already in rcft.db must keep (Lambda, chi), and a vector of it missing from the new set is a
   deletion, refused without --allow-delete; the datum must be in rcft.db.
4. Unless --no-backup, a copy of rcft.db and archive.db as they were (<db dir>/backups/*-pre-merge-<ts>.db, the newest 5
   kept); then archive.db (excluded vectors, Xi certificates, provenance), candidates.db (the candidate sets) and
   rcft.db (spaces, identified vectors, VOAs, realizations), each in one transaction; the merge log goes to archive.db.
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
VOA names: after every merge that writes, the name, TeX form and family of every VOA are computed again from its
construction (`voa-admin charlib names`, the one naming function); the discriminators depend on the whole table, so a
new VOA can add one to the name of a VOA merged before. --rename-voas does only that pass.
One VOA, one row: a VOA is a construction up to what is equal by construction, not a spec. A construction of a plan is
a stored VOA when its content key is that VOA's, or the key of a retired label that the VOA replaced, or when its
canonical form (`voa-admin charlib names`, "canonical") is the VOA's; only a construction that is none of the stored
ones gets a row.
Labels are append-only: a row that leaves rcft.db leaves its label retired, and new rows are numbered after the largest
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


def local_copy(dbdir, conns, tag, keep=5):
    """VACUUM INTO <dbdir>/backups/<name>-<tag>-<ts>.db for each (name, connection); the newest `keep` of each are kept"""
    bdir = dbdir / "backups"
    bdir.mkdir(parents=True, exist_ok=True)
    ts = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    for name, conn in conns.items():
        conn.execute("VACUUM INTO ?", (str(bdir / f"{name}-{tag}-{ts}.db"),))
        for old in sorted(bdir.glob(f"{name}-{tag}-*.db"))[:-keep]:
            old.unlink()


def apply_names(rc):
    """The name, TeX form and family of every VOA from its construction, inside the caller's
    transaction: `voa-admin charlib names` over the whole table (the discriminators depend on it). Returns a report."""
    rows = rc.execute("SELECT id, label, name, name_tex, family, construction FROM voa ORDER BY id").fetchall()
    out = json.loads(admin("charlib", "names", input=json.dumps([{"key": r[1], "spec": json.loads(r[5])} for r in rows])))
    renamed, described = [], []
    for (vid, label, name, tex, fam, _), x in zip(rows, out["names"]):
        assert x["key"] == label
        if not x["family"]:  # the table's CHECK would refuse it: stop before writing anything wrong
            raise RuntimeError(f"{label}: the naming code gives no family ({x['error']})")
        if x["name_tex"] is None:
            described.append({"voa": label, "name": x["name"], "error": x["error"]})
        if (name, tex, fam) != (x["name"], x["name_tex"], x["family"]):
            rc.execute("UPDATE voa SET name = ?, name_tex = ?, family = ? WHERE id = ?", (x["name"], x["name_tex"], x["family"], vid))
            renamed.append({"voa": label, "from": name, "to": x["name"]} if name != x["name"] else {"voa": label, "name": name})
    return {"voas": len(rows), "renamed": renamed, "described": described, "shared": out["unresolved"]}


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
            if have is not None and have != want:
                sys.exit(f"{path} is at schema {have}; this version of the code reads schema {want}")
    rep = json.loads(admin("rcft", "import-mtc", "--rcft", args.rcft, "--mtc", args.mtc,
                           "--report", str(pathlib.Path(args.rcft).with_suffix(".import-report.json"))))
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


LABEL_KIND = {"voa": "voa", "character_vector": "vector"}  # table -> retired_label.kind


def retire(rc, kind, label, content_key, replaced_by, reason):
    """A row leaves rcft.db: its label goes to retired_label and is never given out again. replaced_by always names a
    live row: what pointed at this label now points at its replacement. Schema 7: a vector label is retired as a range
    <space>.<n> .. <space>.<n> of retired_range (no replaced_by: a vector is not replaced by another)."""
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
    rc.execute("UPDATE retired_label SET replaced_by = ? WHERE kind = ? AND replaced_by = ?", (replaced_by, kind, label))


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


class VoaResolver:
    """Which stored VOA is a construction of a plan (one VOA, one row)? By its content key; else by the key of a
    retired label that a stored VOA replaced; else by its canonical form (lib/charlib/naming: two specs with one
    canonical form are one construction). The canonical forms are computed only when a plan brings a key that is
    neither stored nor retired."""

    def __init__(self, rc, plan_voas):
        self.rc = rc
        self.retired = dict(rc.execute("SELECT r.content_key, v.id FROM retired_label r JOIN voa v ON v.label = r.replaced_by "
                                       "WHERE r.kind = 'voa'"))
        stored = {k for (k,) in rc.execute("SELECT content_key FROM voa")}
        unknown = {v["content_key"]: v["construction"] for v in plan_voas
                   if v["content_key"] not in stored and v["content_key"] not in self.retired}
        self.form_of, self.ids_of_form = {}, {}
        if unknown:
            rows = rc.execute("SELECT id, construction FROM voa ORDER BY id").fetchall()
            out = json.loads(admin("charlib", "names", input=json.dumps(
                [{"key": f"voa:{i}", "spec": json.loads(c)} for i, c in rows]
                + [{"key": f"plan:{k}", "spec": unknown[k]} for k in sorted(unknown)])))
            for x in out["names"]:
                where, _, ref = x["key"].partition(":")
                if not x["canonical"]:  # a described construction has no canonical form: it is only itself
                    continue
                if where == "voa":
                    self.ids_of_form.setdefault(x["canonical"], []).append(int(ref))
                else:
                    self.form_of[ref] = x["canonical"]

    def realizes(self, voa_id, vector_id):
        return vector_id is not None and self.rc.execute("SELECT 1 FROM voa_realization WHERE voa_id = ? AND vector_id = ?",
                                                         (voa_id, vector_id)).fetchone() is not None

    def resolve(self, content_key, vector_id=None):
        """(voa id, how) with how = 'stored', 'retired' (the spec of a retired label) or 'construction' (another spec of
        a stored VOA: the same canonical form); (None, None) for a construction that is not stored"""
        row = self.rc.execute("SELECT id FROM voa WHERE content_key = ?", (content_key,)).fetchone()
        if row:
            return row[0], "stored"
        if content_key in self.retired:
            return self.retired[content_key], "retired"
        ids = self.ids_of_form.get(self.form_of.get(content_key, ""), [])
        if ids:  # several rows with this form (a VOA still stored twice): the one on this vector, if any
            return next((i for i in ids if self.realizes(i, vector_id)), ids[0]), "construction"
        return None, None

    def added(self, content_key, voa_id):
        """a row was added for this construction: a later construction of the plans with its canonical form is this VOA"""
        form = self.form_of.get(content_key)
        if form:
            self.ids_of_form.setdefault(form, []).append(voa_id)


def alias_problems(rc, res, resolver):
    """A construction of the plan that is a stored VOA under another spec must sit on a vector that VOA realizes: its
    row map is for the modules of the other spec, so the merge cannot add the realization. Returns the problems."""
    out = []
    for v in res.get("vectors", []):
        if v["verdict"] != "consistent":
            continue
        got = rc.execute("SELECT id FROM character_vector WHERE content_key = ?", (v["content_key"],)).fetchone()
        for voa in voas_of(v):
            vid, how = resolver.resolve(voa["content_key"], got[0] if got else None)
            if how in ("retired", "construction") and not resolver.realizes(vid, got[0] if got else None):
                lab = rc.execute("SELECT label FROM voa WHERE id = ?", (vid,)).fetchone()[0]
                out.append(f"the construction {voa['name']} of the vector a = {dumps(v['a'])} is the VOA {lab} under another spec "
                           f"({how}), and {lab} does not realize this vector")
    return out


RANK = {"open": 0, "identified": 1, "classified": 2}  # a vector's status only moves up


def voas_of(v):
    """the VOAs a plan vector carries: several for a seeded vector (equal characters), the identification otherwise"""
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


def needs_write(rc, space_id, res, allow_delete, resolver, store):
    """does merging this result change rcft.db (a new vector, a status upgrade, a realization, a deletion, completeness)?"""
    old, old_count = rc.execute("SELECT completeness, candidate_count FROM character_space WHERE id = ?", (space_id,)).fetchone()
    if new_completeness(old, res) != old or new_candidate_count(old, old_count, res) != old_count:
        return True
    if is_counted(res):  # no vectors: nothing else to write
        return False
    # schema 7: the candidates (open unless a row says otherwise) and the rows of the identified / classified ones
    skey = res["space"]["content_key"]
    cons = [v for v in res["vectors"] if v["verdict"] == "consistent"]
    deleting = allow_delete and res["method"] != "seed"
    # every candidate only when deletions are possible; else the result's own vectors
    have = {k: (None, "open") for k in (store.keys(skey) if deleting else store.member_keys(skey, cons))}
    have.update({k: (vid, st) for vid, k, st in rc.execute("SELECT id, content_key, status FROM character_vector WHERE space_id = ?", (space_id,))})
    if deleting and set(have) - {v["content_key"] for v in cons}:
        return True
    for v in cons:
        if v["content_key"] not in have or RANK[v["status"]] > RANK[have[v["content_key"]][1]]:
            return True
        for voa in voas_of(v):
            vid, how = resolver.resolve(voa["content_key"], have[v["content_key"]][0])
            if vid is None or (how == "stored" and not resolver.realizes(vid, have[v["content_key"]][0])):
                return True  # a new VOA, or a new realization of a stored one (another spec of a stored VOA: nothing)
    return False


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
    ap.add_argument("--no-backup", action="store_true", help="no pre-merge copies in <db dir>/backups/")
    ap.add_argument("--rename-voas", action="store_true", help="only: every VOA's name, TeX form and family from its construction")
    ap.add_argument("--exotic-references", action="store_true",
                    help="only: the reference of every VOA of kind exotic from data/charlib/exotic.json")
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
    lock = open(dbdir / ".merge.lock", "w")
    fcntl.flock(lock, fcntl.LOCK_EX)
    started = int(time.time())
    if args.exotic_references:  # the reference of an exotic VOA is its entry's (the status of the theorem it rests on)
        ensure_dbs(args)
        entries = {e["id"]: e for e in json.loads((ROOT / "data" / "charlib" / "exotic.json").read_text())["entries"]}
        rc = sqlite3.connect(args.rcft)
        changes = []
        for vid, label, cons, ref in rc.execute("SELECT id, label, construction, reference FROM voa").fetchall():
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
            rep_ = apply_names(rc)
            rc.rollback()
        else:
            if not args.no_backup:
                local_copy(dbdir, {"rcft": rc}, "pre-rename")
            with rc:
                rep_ = apply_names(rc)
                if rep_["renamed"]:
                    rc.execute("INSERT OR REPLACE INTO meta (key, value) VALUES ('updated_at', ?)", (dt.datetime.now().isoformat(timespec="seconds"),))
        print(json.dumps(dict(rep_, dry_run=args.dry_run, n_renamed=len(rep_["renamed"])), indent=1))
        return 0
    if not args.snapshot and not args.seed_plan:
        ap.error("nothing to merge: give --snapshot FILE ... and/or --seed-plan FILE ...")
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
              "refused_deletions": [], "added": {"spaces": 0, "vectors": 0, "voas": 0, "realizations": 0, "excluded": 0,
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

    # ---- one VOA, one row: which stored VOA each construction of the plans is
    resolver = VoaResolver(rc, [voa for _, _, plan in plans for res in plan["results"] for v in res.get("vectors", []) for voa in voas_of(v)])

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
    # bootstrap results first, then the seeds of the same space; a seed is never compared with a bootstrap's vector set
    for (key, is_seed), items in sorted(by_space.items(), key=lambda kv: kv[0][1]):
        ref = items[0][3]
        sig = lambda r: (canonical(r["space"]["lambda"]), canonical(r["space"]["chi"]), canonical(r["space"]["resonant"]), consistent_set(r),
                         r.get("counted"))
        bad = [] if is_seed else [it for it in items[1:] if sig(it[3]) != sig(ref)]
        if bad:
            report["conflicts"].append({"space_key": key, "atlas_id": ref["atlas_id"], "c": ref["c"],
                                        "hosts": sorted({it[1] for it in items}), "detail": "the results of this space disagree"})
            continue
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
        bad_alias = alias_problems(rc, ref, resolver)
        if bad_alias:
            report["blocked"].append({"host": items[0][1], "atlas_id": ref["atlas_id"], "c": ref["c"], "method": ref["method"],
                                      "result_id": ref["result_id"], "why": bad_alias})
            continue
        if not row or needs_write(rc, row[0], ref, args.allow_delete, resolver, store):
            merges.append((key, md, items))
        else:
            report["unchanged"] = report.get("unchanged", 0) + 1
            archive_only.append((key, md, items))

    if args.dry_run:
        report["would_merge"] = [dict({"space_key": k, "atlas_id": it[0][3]["atlas_id"], "c": it[0][3]["c"]},
                                      **({"counted": it[0][3]["counted"]} if is_counted(it[0][3]) else {})) for k, _, it in merges]
        print(json.dumps(report, indent=1))
        return 0

    # ---- local copies before any write
    if (merges or report["conflicts"]) and not args.no_backup:
        local_copy(dbdir, {"rcft": rc, "archive": ar}, "pre-merge")

    now = int(time.time())
    # ---- archive.db first (keyed by content: a rerun after a crash between the two commits is harmless)
    excl_todo = []
    with ar:
        for c in report["conflicts"]:  # one open row per (space, detail)
            if not ar.execute("SELECT 1 FROM conflict WHERE content_key = ? AND detail = ? AND resolved_at IS NULL",
                              (c["space_key"], c["detail"])).fetchone():
                ar.execute("INSERT INTO conflict (content_key, hosts, detail, seen_at) VALUES (?, ?, ?, ?)",
                           (c["space_key"], dumps(c["hosts"]), c["detail"], now))
        for key, md, items in merges + archive_only:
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
    # or not); without --allow-delete the set grows (union), with it the set is the result's. Written before rcft.db:
    # a rerun after a failure finds the points there (the union is idempotent).
    for key, md, items in merges:
        res = items[0][3]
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

    # ---- rcft.db: one transaction
    prov = []
    with rc:
        for key, md, items in merges:
            res = items[0][3]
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
                        rc.execute("DELETE FROM voa_realization WHERE vector_id = ?", (vid,))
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
                for voa in voas_of(v):
                    vid, how = resolver.resolve(voa["content_key"], got[0])
                    if vid is None:  # a construction that is none of the stored VOAs: a new row
                        slug = c_slug(res["c"])
                        k = next_suffix(rc, "voa", f"V{slug}.") + 1  # after the largest label, live or retired
                        # the reference of a new row: the plan's (a seeded exotic VOA: its theorem and status), else NULL
                        rc.execute("INSERT INTO voa (label, content_key, name, name_tex, c, family, construction, reference) "
                                   "VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                                   (f"V{slug}.{k}", voa["content_key"], voa["name"], voa["name_tex"], res["c"], voa["family"],
                                    canonical(voa["construction"]), voa.get("reference")))
                        vid, how = rc.execute("SELECT last_insert_rowid()").fetchone()[0], "stored"
                        resolver.added(voa["content_key"], vid)
                        report["added"]["voas"] += 1
                        prov.append(("voa", voa["content_key"], host, res))
                    if how == "stored":
                        cur = rc.execute("INSERT OR IGNORE INTO voa_realization (voa_id, vector_id, row_map) VALUES (?, ?, ?)",
                                         (vid, got[0], dumps(voa["row_map"])))
                        report["added"]["realizations"] += cur.rowcount
                    else:  # the stored VOA under another spec: no row, and its realization is there (alias_problems)
                        if not resolver.realizes(vid, got[0]):
                            raise RuntimeError(f"{voa['name']} ({how}) is a stored VOA that does not realize the vector {space_label}: "
                                               "two constructions of one canonical form on different vectors")
                        same = report.setdefault("same_voa", {"retired": 0, "construction": []})
                        if how == "retired":
                            same["retired"] += 1
                        else:
                            same["construction"].append({"voa": rc.execute("SELECT label FROM voa WHERE id = ?", (vid,)).fetchone()[0],
                                                         "content_key": voa["content_key"], "name": voa["name"]})
            rc.execute("UPDATE character_space SET label_high = MAX(label_high, ?) WHERE id = ?", (n, space_id))
            if open_keys:  # the provenance of the open candidates: one row for the result (archive.db 3, kind 'vectors')
                prov.append(("vectors", hashlib.sha256("".join(sorted(open_keys)).encode()).hexdigest(), host, dict(res, n_vectors=len(open_keys))))
            inf = store.info(key)
            if inf is not None and not is_counted(res):
                rc.execute("UPDATE character_space SET candidate_count = ?, candidate_source = ?, candidate_state = NULL, viable_count = ? "
                           "WHERE id = ? AND completeness != 'counted'", (inf[1], inf[0], store.viable_orbits(key), space_id))
            report["merged"].append({"space_key": key, "label": space_label, "atlas_id": res["atlas_id"], "c": res["c"],
                                     "hosts": sorted({it[1] for it in items}), "methods": sorted({it[3]["method"] for it in items})})
        if merges:
            # every VOA's name from its construction, discriminators over the whole table
            report["names"] = apply_names(rc)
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
        # alternative constructions of a seeded VOA (equal characters, one VOA): kept here, not as voa rows
        for kind, key, host, res in prov:
            if kind != "voa" or res["method"] != "seed":
                continue
            for v in res["vectors"]:
                if v.get("voa", {}).get("content_key") == key:
                    for a in v.get("alternatives", []):
                        ar.execute("INSERT OR IGNORE INTO provenance (object_kind, content_key, host, job_ref, method, algo_versions, params_hash, "
                                   "code_version, merged_at) VALUES ('construction', ?, 'seed', 'seed:catalogue', 'seed', ?, ?, '', ?)",
                                   (a["content_key"], dumps({"same_voa_as": key, "name": a["name"], "family": a["family"],
                                                             "construction": a["construction"]}), res["params_hash"], now))
        for snap, host, plan in plans:
            if host != "seed":
                ar.execute("INSERT OR REPLACE INTO meta (key, value) VALUES (?, ?)", (f"watermark:{host}", str(snap)))
        ar.execute("INSERT INTO merge_log (started_at, finished_at, host, snapshot, added, updated, deleted, notes) VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                   (started, int(time.time()), ",".join(sorted({h for _, h, _ in plans})), dumps([str(s) for s in snaps]),
                    dumps(report["added"]), dumps(report["updated"]), dumps(report["deleted"]),
                    dumps({"blocked": len(report["blocked"]), "conflicts": len(report["conflicts"]),
                           "refused_deletions": len(report["refused_deletions"]), "counted": len(report["counted"]),
                           "renamed": len(report.get("names", {}).get("renamed", []))})))
    out = dbdir / "merge-reports"
    out.mkdir(parents=True, exist_ok=True)
    (out / f"{dt.datetime.now().strftime('%Y%m%d-%H%M%S')}.json").write_text(json.dumps(report, indent=1) + "\n")
    print(json.dumps(report, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
