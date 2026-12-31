"""Tests for gamma rays that a decay lists more than once, on short made-up
decays.

Run with `python3 -m pytest tests/`.
"""
import sqlite3
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts' / 'build'))
import decay
from repeated import (binding, gamma_listings, read_flags, same_line,
                      surplus_electrons)


def rec(energy, flag=' '):
    return f' 99YY  G {energy:<10}'.ljust(76) + flag


def test_flags_of_decay_datasets():
    lines = [' 99YY    99XX EC DECAY (2 H)', rec('300.1', '&'), rec('X+5'), '',
             ' 99YY    ADOPTED LEVELS, GAMMAS', rec('300.1'), '',
             ' 99YY    99XX EC DECAY (5 M)', rec('410', '@')]
    assert read_flags(lines) == {'99XX': [(300.1, '&'), (410.0, '@')]}


@pytest.mark.parametrize('marks,places', [
    ('', [2, 2]), ('&&', [2, 2]), ('*', [2, 2]), ('@@', [1, 1]), (' ', [1, 1])])
def test_equal_listings(marks, places):
    got = gamma_listings([(300.0, 20.0, 1.0)] * 2, [(300.0, m) for m in marks])
    assert [x.places for x in got] == places
    assert [x.first for x in got] == [True, places[1] == 1]
    assert {x[:3] for x in got} == {(300.0, 20.0, 1.0)}


def test_slightly_different_listings():
    lines = [(300.2, 21.0, None), (300.0, 20.0, 1.0), (301.0, 19.0, 1.0)]
    marked = [(e, '&') for e, _, _ in lines]
    got = gamma_listings(lines, marked)
    assert got[0] == (300.1, 20.5, 1.0, 2, True)
    assert got[1] == (300.1, 20.5, 1.0, 2, False)
    assert got[2] == (301.0, 19.0, 1.0, 1, True)
    assert {x.places for x in gamma_listings(lines)} == {1}
    # too different to be one intensity
    lines[0] = (300.2, 25.0, None)
    assert {x.places for x in gamma_listings(lines, marked)} == {1}


def test_equal_intensities_at_the_level_differences():
    lines = [(569.0, 11.1, 0.6), (570.6, 11.1, 0.6)]
    marked = [(e, '&') for e, _, _ in lines]
    assert [x[:4] for x in gamma_listings(lines, marked)] == \
        [(569.8, 11.1, 0.6, 2)] * 2
    assert all(x.first for x in gamma_listings(lines, marked[:1]))
    lines[1] = (570.6, 11.0, 0.6)
    assert all(x.first for x in gamma_listings(lines, marked))


def test_copy_without_a_level():
    a, b = (300.0, 20.0, 1.0), (300.0, 20.0, 2.0)
    for mark, copy, two_places in ((' ', True, False), ('@', False, False),
                                   ('&', True, True)):
        assert same_line(a, b, [(300.0, mark)], unplaced=True) is copy
        assert same_line(a, b, [(300.0, mark)]) is two_places
    b = (301.0, 20.0, 1.0)
    assert same_line(a, b, [(300.0, '&'), (301.0, '&')], unplaced=True)
    assert not same_line(a, b, [], unplaced=True)


def test_line_divided_over_three_places():
    """Two of the three parts are equal by chance."""
    lines = [(663.4, 0.05, None), (663.4, 0.4, None), (663.4, 0.4, None)]
    assert all(x.first for x in gamma_listings(lines, [(663.4, '@')] * 3))


def test_electrons_of_a_repeated_line():
    assert binding([300.0, 500.0], [212.0, 412.0, 470.0]) == 88.0
    lines = [(300.0, 20.0, None)] * 2 + [(500.0, 5.0, None)] * 2
    rows = [('K', 212.0, 2.0), ('K', 212.0, 2.2), ('L', 285.0, 0.4),
            ('K', 412.0, 0.1), ('K', 412.0, 0.1), ('L', 485.0, 0.02)]
    energies = [x[0] for x in lines]
    got = surplus_electrons(rows, energies, gamma_listings(
        lines, [(500.0, '@')]))
    assert got == {0: pytest.approx(2.1), 1: None}
    assert surplus_electrons(rows, energies, gamma_listings(
        lines, [(300.0, '@'), (500.0, '@')])) == {}


def _g(e, i, start='', end='', cc=''):
    return {'energy': str(e), 'intensity': str(i), 'unc_i': '',
            'start_level_energy': str(start), 'end_level_energy': str(end),
            'conversion_coeff': str(cc), 'p_energy': '0', 'decay': 'B-'}


def test_build_stores_a_line_once(monkeypatch):
    """The stored tables and the feeding of an isomer count one line."""
    files = {'decay_rads_g.csv': [_g(300, 20, 400, 100, 0.5),
                                  _g(300, 20, 700, 400), _g(300, 20),
                                  _g(250, 3), _g(180, 2, 180, 0),
                                  _g(180, 2)],
             'decay_rads_e.csv': [dict(_g(212, 2), type='CE', shell='K')
                                  for _ in range(2)]}
    monkeypatch.setattr(decay, 'rad_rows',
                        lambda a, symbol, fname: files.get(fname, []))
    monkeypatch.setattr(decay, 'load_flags', lambda: {
        '99ZR': [(300.0, '&'), (180.0, '@')]})
    con = sqlite3.connect(':memory:')
    decay.build_radiation(con, [(99, 40, 'Zr', {'jp': ''})], {(99, 40): []},
                          {}, {})
    assert con.execute('SELECT energy, intensity FROM gammas').fetchall() == \
        [(300.0, 20.0), (180.0, 2.0), (250.0, 3.0), (180.0, 2.0)]
    assert con.execute('SELECT energy, intensity, notes FROM electrons'
                       ).fetchall() == [(212.0, 2.0, 'CE K')]
    states = [('g', 0.0, 0.0, '', '')]
    feed = decay.isomer_feeding(99, 'Zr', states, states[0], 'B-',
                                [(1, 100.0, '')], [(300.0, '&')])
    assert feed == {1: pytest.approx(15.0)}


if __name__ == '__main__':
    sys.exit(pytest.main([__file__, '-q']))
