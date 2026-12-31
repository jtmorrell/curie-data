"""Tests for scripts/build/ziegler.py.

Each test builds a small ziegler.db-shaped file; nothing reads the shipped
data.

Run with `python3 -m pytest tests/`.
"""
import sqlite3
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'scripts' / 'build'))
import ziegler  # noqa: E402
from restamp import sha256_of  # noqa: E402


@pytest.fixture
def source(tmp_path):
    path = tmp_path / 'source.db'
    con = sqlite3.connect(path)
    con.execute('CREATE TABLE weights (Z INTEGER, amu REAL, density REAL)')
    con.executemany('INSERT INTO weights VALUES (?,?,?)',
                    [(z, 2.0*z, 1.0) for z in range(1, 93)])
    con.execute('CREATE TABLE compounds (compound TEXT, density REAL, '
                'weights TEXT)')
    con.executemany('INSERT INTO compounds VALUES (?,?,?)',
                    [(c, 1.0, 'H:1.0') for c in [*ziegler.COMPOUNDS, 'H2O']])
    con.commit()
    con.close()
    return path


def _rows(path, sql):
    con = sqlite3.connect(path)
    try:
        return con.execute(sql).fetchall()
    finally:
        con.close()


def test_only_the_listed_entries_change_and_the_file_is_stamped(source, tmp_path):
    out = tmp_path / 'out.db'
    sha, size = ziegler.build(source, out, 'v9.1', sha256_of(source))
    assert (sha, size) == (sha256_of(out), out.stat().st_size)
    weights = {z: (m, d) for z, m, d in _rows(out, 'SELECT * FROM weights')}
    listed = {ziegler.ELEMENTS.index(e)
              for e in [*ziegler.MASSES, *ziegler.DENSITIES]}
    assert {z for z, r in weights.items() if r != (2.0*z, 1.0)} == listed
    assert weights[42] == (95.95, 1.0)
    assert weights[18] == (36.0, 1.662e-3)
    compounds = {c: (d, w) for c, d, w in _rows(out, 'SELECT * FROM compounds')}
    assert compounds == {**ziegler.COMPOUNDS, 'H2O': (1.0, 'H:1.0')}
    assert _rows(out, 'SELECT library, generation FROM _version') == [
        ('ziegler', 'v9.1')]


def test_another_source_is_refused(source, tmp_path):
    with pytest.raises(ValueError, match='not the file with sha256'):
        ziegler.build(source, tmp_path / 'out.db', 'v9.1')
    assert not (tmp_path / 'out.db').exists()


def test_a_missing_entry_is_refused(source, tmp_path):
    con = sqlite3.connect(source)
    con.execute("DELETE FROM compounds WHERE compound='Kapton'")
    con.commit()
    con.close()
    with pytest.raises(ValueError, match='0 rows changed'):
        ziegler.build(source, tmp_path / 'out.db', 'v9.1', sha256_of(source))
    assert sorted(p.name for p in tmp_path.iterdir()) == ['source.db']
