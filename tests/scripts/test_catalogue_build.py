"""voa-admin catalogue build: the series families, the shipped spec list data/catalogue/specs.json, and the gluing
partners of a few data, checked through the written catalogue.db."""
import hashlib
import json
import os
import pathlib
import sqlite3
import subprocess
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
ADMIN = pathlib.Path(os.environ.get("VOA_ADMIN", ROOT / "build" / "release" / "bin" / "voa-admin"))
SPECS = ROOT / "data" / "catalogue" / "specs.json"
# one spec of each quick kind (the heavy kinds, e.g. the commutants in V_E8 x V_E8, take seconds to minutes each)
QUICK = ["0001", "0229", "0329", "0330", "0340", "0365", "0372", "0441", "0477", "0517", "0572", "0609"]


@pytest.fixture(scope="module")
def mtc(tmp_path_factory):
    if not ADMIN.exists():
        pytest.skip("build voa-admin first")
    out = tmp_path_factory.mktemp("mtc") / "mtc.json"
    p = subprocess.run([sys.executable, str(ROOT / "scripts" / "import-atlas.py"), "--out", str(out), "--rank-max", "7"],
                       capture_output=True, text=True, env={**os.environ, "VOA_ADMIN": str(ADMIN)})
    assert p.returncode == 0, p.stderr
    return out


@pytest.fixture(scope="module")
def catalogue(tmp_path_factory, mtc):
    out = tmp_path_factory.mktemp("cat") / "catalogue-test.db"
    # depth 20: the identification of the theories' modular data needs more than about 12 coefficients
    p = subprocess.run([str(ADMIN), "catalogue", "build", "--out", str(out), "--depth", "20", "--mtc", str(mtc)],
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    return out, json.loads(p.stdout)


def test_report(catalogue):
    _, rep = catalogue
    assert rep["failed"] == []
    assert rep["series"] == 0 and rep["native"] == rep["theories"]
    dropped = {x["name"]: x["as"] for x in rep["same_voa"]}
    assert dropped["V_E8"] == ["V_E8"]          # L_1(E8), named V_E8: the holomorphic entry is kept
    assert dropped["PF4"] == ["U1(6)^+"]         # V_sqrt6Z^+ = PF_4
    families = {"holomorphic", "exotic", "minimal", "minimal-D", "minimal-E", "affine", "affine-ext", "lattice", "parafermion",
                "product", "extension", "orbifold", "commutant"}
    assert all(x["family"] in families for x in rep["same_voa"])
    assert rep["described"] == []
    assert rep["md_identified"] > 0


def test_rows(catalogue):
    path, rep = catalogue
    db = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    n = db.execute("SELECT count(*) FROM theory").fetchone()[0]
    assert n == rep["theories"]
    fam = dict(db.execute("SELECT family, count(*) FROM theory GROUP BY family"))
    assert fam["holomorphic"] == 74
    assert fam["minimal-E"] == 4
    # holomorphic entries with equal characters are kept and linked
    same = db.execute("SELECT count(*) FROM theory t JOIN theory u ON u.id = t.same_characters_as "
                      "WHERE t.family = 'holomorphic'").fetchone()[0]
    assert same >= 41
    # every module stored to the requested depth, exact integers
    for (s,) in db.execute("SELECT series FROM module_character LIMIT 200"):
        v = json.loads(s)
        assert len(v) == 20 and all(isinstance(x, (int, str)) for x in v)
    assert db.execute("SELECT value FROM meta WHERE key = 'depth'").fetchone()[0] == "20"


def test_spec_list_loads():
    d = json.loads(SPECS.read_text())
    ids = [v["spec_id"] for v in d["tables"].values()]
    assert len(ids) == len(set(ids)) == 635
    for v in d["tables"].values():
        assert set(v) == {"spec", "spec_id"} and isinstance(v["spec"], dict) and v["spec"].get("kind")
        canon = json.dumps(v["spec"], sort_keys=True, separators=(",", ":"), ensure_ascii=False)
        assert hashlib.sha256(canon.encode()).hexdigest() == v["spec_id"]   # charlib::spec_id
    assert list(d["tables"]) == sorted(d["tables"])  # the build adds them in key order


def test_spec_subset_builds(tmp_path):
    if not ADMIN.exists():
        pytest.skip("build voa-admin first")
    d = json.loads(SPECS.read_text())["tables"]
    sub = {k: d[k] for k in QUICK}
    (tmp_path / "subset.json").write_text(json.dumps({"tables": sub}))
    out = tmp_path / "subset.db"
    p = subprocess.run([str(ADMIN), "catalogue", "build", "--no-families", "--depth", "12", "--specs", str(tmp_path / "subset.json"),
                        "--out", str(out)], capture_output=True, text=True)
    assert p.returncode == 0, p.stderr
    rep = json.loads(p.stdout)
    assert rep["failed"] == [] and rep["theories"] == len(QUICK)
    db = sqlite3.connect(f"file:{out}?mode=ro", uri=True)
    assert {k for (k,) in db.execute("SELECT content_key FROM theory")} == {v["spec_id"] for v in sub.values()}
    assert len({v["spec"]["kind"] for v in sub.values()}) == len(QUICK)


# (Atlas datum, c) -> the central charges of its gluing partners in the catalogue (the same with the full catalogue)
GOLDEN_PARTNERS = {
    ("B03-00019", "33/2"): {("15/2",)}, ("B03-00020", "47/2"): {("1/2",)}, ("B03-00002", "160/7"): set(),
    ("B04-00022", "111/5"): {("9/5",)}, ("B04-00049", "17"): {("7",)}, ("B07-00000", "22"): {("2",)},
    ("B06-00139", "17"): {("7",)},
}


def test_golden_partners(catalogue, mtc):
    cat, _ = catalogue
    recs = {r["atlas_id"]: r for r in json.load(open(mtc))["records"]}
    for (aid, c), want in GOLDEN_PARTNERS.items():
        p = subprocess.run([str(ADMIN), "catalogue", "partners", "--catalogue", str(cat), "--c", c],
                           input=json.dumps(recs[aid]), capture_output=True, text=True)
        assert p.returncode == 0, p.stderr
        got = {(x["c"],) for x in json.loads(p.stdout)}
        assert got == want, (aid, c, json.loads(p.stdout))
        assert len(json.loads(p.stdout)) == len(want)  # one partner each (no duplicate characters)
