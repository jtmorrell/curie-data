"""Tests for scripts/build/iaea_monitors.py, on a small source archive.

Run with `python3 -m pytest tests/`.
"""
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts' / 'build'))
import iaea_monitors  # noqa: E402


def _zip(folder, stem, heading):
    folder.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(folder / f'{stem}t.zip', 'w') as zf:
        zf.writestr(f'{stem}.txt', f'{heading}\n10.0\t43.0\t4.0\n12.0\t100.0\t9.0\n')


def test_only_the_file_with_the_wrong_heading_is_relabelled(tmp_path, monkeypatch):
    folder = tmp_path / 'iaea-medical' / 'gamma'
    _zip(folder, 'cdp10in', '110Cd(p,n)110mIn')
    _zip(folder, 'cdd10in', '110Cd(d,2n)110mIn')
    monkeypatch.setattr(iaea_monitors, 'ARCHIVE_ROOT', tmp_path)
    reactions, conflicts, skipped = iaea_monitors.collect()
    assert set(reactions) == {('110CD', 'p', 'n', '110INg'), ('110CD', 'd', '2n', '110INm')}
    assert not conflicts and not skipped
    assert [r[1] for r in iaea_monitors.build_grid(
        ('110CD', 'p', 'n', '110INg'), reactions['110CD', 'p', 'n', '110INg'], announce=None)] == [43.0, 100.0]
