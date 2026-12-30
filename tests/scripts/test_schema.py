"""Every schema/*.sql file loads into SQLite and declares its schema_version."""
import pathlib
import sqlite3

ROOT = pathlib.Path(__file__).resolve().parents[2]
VERSION = {"rcft": "7", "bootstrap_data": "4", "archive": "4", "catalogue": "1", "candidates": "2"}  # bump with the schema file


def test_every_schema_loads():
    files = sorted((ROOT / "schema").glob("*.sql"))
    assert {f.stem for f in files} == set(VERSION)
    for f in files:
        con = sqlite3.connect(":memory:")
        con.executescript(f.read_text())
        assert con.execute("select value from meta where key='schema_version'").fetchone() == (VERSION[f.stem],), f
