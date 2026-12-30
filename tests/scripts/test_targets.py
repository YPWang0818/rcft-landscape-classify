"""The ladder rule and the c windows of scripts/create-bootstrap-data-db.py."""
import importlib.util
import json
import pathlib
import subprocess
import sys
from fractions import Fraction as F

ROOT = pathlib.Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("cbd", ROOT / "scripts" / "create-bootstrap-data-db.py")
cbd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cbd)
W = [[0, 8], [8, 16], [16, 24]]


def test_rungs():
    assert cbd.rungs(F(14, 5), W, F(1)) == [F(14, 5), F(54, 5), F(94, 5)]   # Fibonacci-like
    assert cbd.rungs(F(1), W, F(1)) == [F(9), F(17)]                       # c = 1 is classification territory
    assert cbd.rungs(F(1, 2), W, F(1)) == [F(17, 2), F(33, 2)]            # Ising: c = 1/2 classified
    assert cbd.rungs(F(0), W, F(1)) == [F(8), F(16), F(24)]               # c = 24 included, c = 0 is not in (0, 8]


def test_target_key_is_stable():
    assert cbd.target_key("abc", F(33, 2)) == cbd.target_key("abc", F(66, 4))
    assert len(cbd.target_key("abc", F(1))) == 64


def records():
    """three toy records: only the fields the script reads"""
    def rec(aid, rank, c8):
        return {"atlas_id": aid, "content_key": aid.lower(), "rank": rank, "c_mod8": c8, "pseudo_unitary": True, "N": 1,
                "h": [], "S": [], "dual": [], "fusion": [], "atlas_to_canonical": list(range(rank))}
    return {"meta": {}, "records": [rec("B02-00000", 2, "0"), rec("B03-00000", 3, "1/2"), rec("B12-00000", 12, "14/5")]}


def dry_run(tmp_path, *args):
    (tmp_path / "mtc.json").write_text(json.dumps(records()))
    r = subprocess.run([sys.executable, str(ROOT / "scripts" / "create-bootstrap-data-db.py"), "--out", str(tmp_path / "x.db"),
                        "--mtc", str(tmp_path / "mtc.json"), "--dry-run", *args], capture_output=True, text=True, check=True)
    return json.loads(r.stdout)


def test_windows(tmp_path):
    assert dry_run(tmp_path)["targets"] == 3 + 2 + 3          # c = 8, 16, 24 | 17/2, 33/2 | 14/5, 54/5, 94/5
    assert dry_run(tmp_path, "--c-below", "24")["targets"] == 7
    assert dry_run(tmp_path, "--c-max", "8")["targets"] == 2  # 8 and 14/5
    assert dry_run(tmp_path, "--c-min", "8", "--c-below", "24")["targets"] == 5  # 16 | 17/2, 33/2 | 54/5, 94/5
    assert dry_run(tmp_path, "--rank-max", "3")["per_rank"] == {"2": 3, "3": 2}
