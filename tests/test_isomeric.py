"""Tests for the decay modes of excited states and the lower states that
their isomeric transitions reach, on short ENSDF and NUBASE records.

Run with `python3 -m pytest tests/`.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts' / 'build'))
from decay import level_token, modes_without_data, nubase_modes
from isomeric import (isomer_shares, level_of, level_tolerance, only_isomeric,
                      read_adopted)


def rec(kind, energy='', ri='', cc='', ti='', cont=' ', text=''):
    ln = f' 99XX{cont} {kind} ' + (text or energy.ljust(12) + ri.ljust(8))
    return ln.ljust(55) + cc.ljust(9) + ti.ljust(16)


# levels 0, 100 (m1), 200 (no gamma rays), 300, 500 (m2): from 500, 1/4 of
# the photons go to 300 with conversion coefficient 2, so 1/2 of the
# transitions; the 300 keV level goes to 100 and 0 in the ratio 3 to 1
LINES = [' 99XX    ADOPTED LEVELS, GAMMAS', rec('L', '0.0'), rec('L', '100'),
         rec('G', '100', '100'), rec('L', '200'), rec('L', '300'),
         rec('G', '200', '75'), rec('G', '300', '25'), rec('L', '500'),
         rec('L', cont='2', text='%IT=99.5$%B-=0.5'),
         rec('G', '200.3', '25', '2.0'), rec('G', '500', '75'), '',
         ' 99XX    98XX B- DECAY', rec('L', '700')]
STATES = [('g', 0.0, 0.0, '', ''), ('m1', 0.1, 100.0, '', ''),
          ('m2', 0.5, 500.0, '', '')]


@pytest.fixture
def levels():
    return read_adopted(LINES, level_token)['99XX']


def test_adopted_levels(levels):
    assert [x['e'][0] for x in levels] == [0.0, 100.0, 200.0, 300.0, 500.0]
    assert levels[-1]['modes'] == {'IT': 99.5, 'B-': 0.5}
    assert levels[-1]['g'][0] == (200.3, pytest.approx(75.0), None)


def test_first_isomer_reached(levels):
    got = isomer_shares(levels, STATES[2], STATES)
    assert got == {'m1': pytest.approx(0.375), 'g': pytest.approx(0.625)}
    # the way ends at a level without gamma rays: unknown, unless less than
    # half goes there
    levels[-1]['g'].append((300.0, 100.0, None))
    assert isomer_shares(levels, STATES[2], STATES) == {
        'm1': pytest.approx(0.375), 'g': pytest.approx(0.625)}
    levels[-1]['g'].append((300.0, 100.0, None))
    assert isomer_shares(levels, STATES[2], STATES) == {}


def test_level_found_within_its_uncertainty(levels):
    assert [level_tolerance(*x) for x in (
        ('500', '7'), ('500', '3'), ('500.12', '9'), ('500.1', '20'),
        ('500', 'SY'), ('500+X', '3'), ('5.0E2', '3'))] == \
        [5.0, 3.0, 1.0, 2.0, 1.0, 3.0, 1.0]
    state = ('m2', 0.503, 503.0, '', '')
    assert level_of(levels, state) is None
    levels[-1]['tol'] = 5.0
    assert level_of(levels, state) is levels[-1]


def test_no_intensities_share_equally(levels):
    levels[-1]['g'] = [(e, 0.0, None) for e, _, _ in levels[-1]['g']]
    assert isomer_shares(levels, STATES[2], STATES) == {
        'm1': pytest.approx(0.375), 'g': pytest.approx(0.625)}


def test_only_isomeric(levels):
    m1, m2 = STATES[1:]
    assert only_isomeric(levels, m1, 60.0, [])        # it emits a gamma ray
    assert not only_isomeric(levels, m1, 60.0, ['IT', 'B-'])
    assert only_isomeric(levels, m1, 1e-6, ['IT', 'B-'])
    assert not only_isomeric(levels, m1, 1e-6, ['IT', 'A'])
    assert not only_isomeric(levels, m2, 60.0, [])    # ENSDF names B-
    none = ('m3', 0.2, 200.0, '', '')
    assert not only_isomeric(levels, none, 60.0, [])
    assert only_isomeric(levels, none, 1e-6, [])


def test_nubase_modes():
    assert nubase_modes('IT=86 2;B-=14 2') == [('IT', 86.0), ('B-', 14.0)]
    assert nubase_modes('B+~100;IT ?') == [('EC+B+', 100.0), ('IT', None)]
    assert nubase_modes('IT~100; B-<1.5') == [('IT', 100.0), ('B-', None)]
    assert nubase_modes('IS=0.01176 32;B- ?') == [('B-', None)]
    assert nubase_modes('IT=60#') == [('IT', None)]
    assert nubase_modes('') == []


def test_order_of_the_sources(levels):
    nb = {'exc_kev': 100.0, 'hl_sec': 60.0, 'jp': '',
          'modes': [('IT', 86.0), ('B-', 14.0)]}
    args = 99, 40, STATES[1]
    assert modes_without_data({(99, 40, 1): nb}, *args, 60.0, [], levels) \
        == [('IT', 86.0), ('B-', 14.0)]
    # another half-life: another state
    assert modes_without_data({(99, 40, 1): nb}, *args, 1e-6, [], levels) \
        == [('IT', 100.0)]
    # unless it is a limit that agrees
    for hl, operator, same in ((1.0, 'GT', True), (100.0, 'GT', False),
                               (900.0, 'LT', True), (1.0, 'LT', False)):
        assert (len(modes_without_data({(99, 40, 1): nb}, *args, hl, [],
                                       levels, operator)) == 2) is same
    nb['modes'] = [('IT', None), ('B-', None)]
    assert modes_without_data({(99, 40, 1): nb}, *args, 60.0, [], levels) == []


def test_estimated_energy_does_not_identify_a_state():
    """The energy of a level at 0+X was itself taken from NUBASE."""
    nb = {'exc_kev': 100.0, 'jp': '(3+)', 'modes': [('A', 100.0)]}

    def modes(spin, half_life, nubase_half_life):
        nb['hl_sec'] = nubase_half_life
        return modes_without_data({(99, 40, 1): nb}, 99, 40,
                                  ('m1', 0.1, 0.0, 'X', spin), half_life,
                                  [], [])
    assert modes('(7+)', None, None) == []
    assert modes('3+', None, None) == [('A', 100.0)]
    assert modes('(7+)', 60.0, 60.0) == [('A', 100.0)]


if __name__ == '__main__':
    sys.exit(pytest.main([__file__, '-q']))
