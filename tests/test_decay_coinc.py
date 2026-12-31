"""Tests for the photon pairs calculated from level schemes in decay_coinc.

Each scheme is small enough that its pairs follow by hand; the expected
values in the tests are written out as those products.

Run with `python3 -m pytest tests/` or directly with
`python3 tests/test_decay_coinc.py`.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts' / 'build'))
from decay import positron_endpoint, positron_mean
from decay_coinc import (ISOMER_HALFLIFE_CUT_S, Scheme, Transition, k_capture,
                         limited, read_scheme, same_level, state_pairs)

G, A, B, C = (('', e) for e in (0.0, 100.0, 300.0, 700.0))


def gg(scheme):
    out = {}
    for t, v, p in scheme.gamma_gamma():
        out[(t.e, v.e)] = out.get((t.e, v.e), 0.0) + p
    return out


def test_simple_cascade():
    """Two gamma rays in a row, the second with conversion coefficient 1:
    half of the decays that emit the first also emit the second."""
    s = Scheme([Transition(200.0, 80.0, B, A), Transition(100.0, 40.0, A, G, 1.0)])
    assert gg(s) == {(200.0, 100.0): pytest.approx(80.0 * 0.5)}


def test_branched_cascade():
    """From B, 3/4 go through A and 1/4 straight to the ground state; the
    crossover is in coincidence with the gamma ray above B only."""
    s = Scheme([Transition(400.0, 80.0, C, B), Transition(200.0, 60.0, B, A),
                Transition(300.0, 20.0, B, G), Transition(100.0, 60.0, A, G)])
    p = gg(s)
    assert p[(400.0, 200.0)] == pytest.approx(80.0 * 0.75)
    assert p[(400.0, 300.0)] == pytest.approx(80.0 * 0.25)
    assert p[(400.0, 100.0)] == pytest.approx(80.0 * 0.75)
    assert p[(200.0, 100.0)] == pytest.approx(60.0)
    assert (300.0, 100.0) not in p


@pytest.mark.parametrize('level, half_life, pairs', [
    # a slow middle level separates the photons before and after it
    (B, 1.0, {(200.0, 100.0)}),
    (A, 1.0, {(400.0, 200.0)}),
    # what leaves a slow level is in coincidence with what follows it
    (C, 1.0, {(400.0, 200.0), (400.0, 100.0), (200.0, 100.0)}),
    (B, ISOMER_HALFLIFE_CUT_S, {(400.0, 200.0), (400.0, 100.0), (200.0, 100.0)}),
    (B, None, {(400.0, 200.0), (400.0, 100.0), (200.0, 100.0)})])
def test_slow_level(level, half_life, pairs):
    s = Scheme([Transition(400.0, 50.0, C, B), Transition(200.0, 50.0, B, A),
                Transition(100.0, 50.0, A, G)], {level: half_life})
    assert set(gg(s)) == pairs


def test_only_the_slow_path_is_cut():
    """C reaches A directly (prompt) and through the slow level B: only the
    direct share is in coincidence with what leaves A."""
    s = Scheme([Transition(600.0, 30.0, C, A), Transition(400.0, 70.0, C, B),
                Transition(200.0, 70.0, B, A), Transition(100.0, 100.0, A, G)],
               {B: 1.0})
    p = gg(s)
    assert p[(600.0, 100.0)] == pytest.approx(30.0)
    assert (400.0, 100.0) not in p
    assert p[(200.0, 100.0)] == pytest.approx(70.0)


def test_annihilation_pairs_use_the_feeding_of_the_level():
    """B is fed by capture alone, A by positrons (30) and from B (50): the
    gamma ray of B has no annihilation partner, that of A in 30 of 80."""
    s = Scheme([Transition(200.0, 50.0, B, A), Transition(100.0, 80.0, A, G)],
               feed={B: (0.0, 50.0), A: (30.0, 0.0)})
    p = {t.e: x for t, x in s.gamma_511()}
    assert p[200.0] == 0.0
    assert p[100.0] == pytest.approx(2 * 30.0)


def test_annihilation_pairs_end_at_a_slow_level():
    s = Scheme([Transition(200.0, 50.0, B, A), Transition(100.0, 50.0, A, G)],
               {A: 1.0}, {B: (50.0, 0.0)})
    p = {t.e: x for t, x in s.gamma_511()}
    assert p == {200.0: pytest.approx(100.0), 100.0: 0.0}


def test_k_vacancies_before_and_after():
    """Capture feeds B (100, all K). The 200 keV transition has K
    conversion coefficient 0.25 (80 photons, 20 K electrons), the 100 keV
    transition 1.0 (50 and 50)."""
    s = Scheme([Transition(200.0, 80.0, B, A, 0.25, 0.25),
                Transition(100.0, 50.0, A, G, 1.0, 1.0)], feed={B: (0.0, 100.0)})
    n = {t.e: x for t, x in s.gamma_vacancy({B: 100.0})}
    assert n[200.0] == pytest.approx(80.0 * (1.0 + 0.5))
    assert n[100.0] == pytest.approx(50.0 * (1.0 + 0.2))


def test_vacancies_do_not_cross_a_slow_level():
    s = Scheme([Transition(200.0, 80.0, B, A, 0.25, 0.25),
                Transition(100.0, 50.0, A, G, 1.0, 1.0)], {A: 1.0}, {B: (0.0, 100.0)})
    n = {t.e: x for t, x in s.gamma_vacancy({B: 100.0})}
    assert n == {200.0: pytest.approx(80.0), 100.0: 0.0}


def test_k_capture_meets_the_stored_vacancies():
    feed = {G: (0.0, 40.0), B: (0.0, 60.0)}
    k = k_capture(feed, 400.0, 30.0, 80.0)
    assert sum(k.values()) == pytest.approx(80.0)
    # the share of K capture is smaller at the smaller transition energy
    assert k[B] / 60.0 < k[G] / 40.0
    # and none is left where the energy is below the K binding energy
    assert B not in k_capture(feed, 320.0, 30.0)


@pytest.mark.parametrize('token, start, e_gamma, want', [
    ('474.06', None, None, ('', 474.059)),
    ('464.8', None, None, ('', 464.83)),
    ('0.0', None, None, ('', 0.0)),
    ('104.05', ('X', 282.17), 178.0, ('X', 104.05)),
    ('104.05', ('X', 282.17), 150.0, ('', 104.05)),
    ('510.2', None, None, ('', 510.2)),
    ('', None, None, None)])
def test_level_names(token, start, e_gamma, want):
    levels = {('', 0.0), ('', 474.059), ('', 464.83), ('X', 104.05), ('X', 282.17)}
    assert same_level(token, levels, start, e_gamma) == want


@pytest.mark.parametrize('p, want', [
    (60.0, 60.0),     # below both lines
    (76.0, 70.0),     # above the second by less than twice its uncertainty
    (90.0, 90.0)])    # a contradiction is kept
def test_pair_above_its_line(p, want):
    assert limited(p, Transition(361.2, 97.0, B, A, u=1.0),
                   Transition(67.07, 70.0, A, G, u=7.0)) == want


def test_pairs_of_a_read_scheme():
    """From file rows to pairs: a K electron belongs to the gamma ray one
    binding energy above it, and the K lines share the vacancies as their
    stored intensities."""
    g = [{'energy': '200', 'intensity': '80', 'start_level_energy': '300', 'end_level_energy': '100.0'},
         {'energy': '100', 'intensity': '40', 'start_level_energy': '100.02', 'end_level_energy': '0', 'conversion_coeff': '1'}]
    e = [{'energy': '70', 'intensity': '40', 'type': 'CE', 'shell': 'K'}]
    s = read_scheme(g, e, [], 30.0)
    p = {(a, b, t): i for a, b, t, i, _ in state_pairs(s, (0.9, 30.0, {}), {25.0: 27.0, 28.0: 9.0}, 0.0, 0.0)}
    assert p[(200.0, 100.0, 'g')] == pytest.approx(40.0)
    assert p[(200.0, 25.0, 'XR')] == pytest.approx(80.0 * 0.5 * 0.9 * 0.75)
    assert p[(200.0, 28.0, 'XR')] == pytest.approx(80.0 * 0.5 * 0.9 * 0.25)


def _row(e, i, a, b, hl=''):
    return {'energy': str(e), 'intensity': str(i), 'start_level_energy': str(a),
            'end_level_energy': str(b), 'start_level_hl': str(hl)}


CASCADE = [_row(200, 50, 300, 100), _row(100, 50, 100, 0)]


def test_half_life_from_the_daughter_levels():
    levels = [{'shift': '', 'energy': 99.8, 'unc_energy': None, 'hl_sec': 15.7},
              {'shift': 'X', 'energy': 100.0, 'unc_energy': None, 'hl_sec': None}]
    assert gg(read_scheme(CASCADE, [], [], None)) == {(200.0, 100.0): 50.0}
    assert gg(read_scheme(CASCADE, [], [], None, levels)) == {}
    # the two files can differ by the uncertainty of the level energy
    for unc, pairs in ((4.0, 0), (1.5, 1), (None, 1)):
        far = [{'shift': '', 'energy': 102.0, 'unc_energy': unc, 'hl_sec': 0.6}]
        assert len(gg(read_scheme(CASCADE, [], [], None, far))) == pairs
    # one given with the gamma rays is preferred
    rows = [CASCADE[0], _row(100, 50, 100, 0, '1e-9')]
    assert gg(read_scheme(rows, [], [], None, levels)) == {(200.0, 100.0): 50.0}


def test_second_placement_without_an_intensity():
    """200 keV is listed again above the 300 keV level, without an
    intensity: it gives no pairs there."""
    rows = [_row(200, '', 500, 300), *CASCADE]
    assert gg(read_scheme(rows, [], [], None)) == {(200.0, 100.0): 50.0}


def test_only_exit_without_an_intensity():
    """The 5 keV transition has no intensity, but the 105 keV level has no
    other exit, so the cascade goes on; with two such exits it is unknown."""
    rows = [_row(195, 50, 300, 105), _row(5, '', 105, 100), _row(100, 50, 100, 0)]
    assert gg(read_scheme(rows, [], [], None)) == {(195.0, 100.0): 50.0}
    # a slow level can decay in another way, so nothing goes on from it
    slow = [{'shift': '', 'energy': 105.0, 'unc_energy': None, 'hl_sec': 24.5}]
    s = read_scheme(rows, [], [], None, slow)
    assert gg(s) == {} and s.exits == {}
    rows.append(_row(105, '', 105, 0))
    assert gg(read_scheme(rows, [], [], None)) == {}


def test_missing_end_level():
    """Without an end level a gamma ray still counts among the decays of its
    level (40 of 50 at 300 keV); paceENSDF can give the end level."""
    rows = [_row(400, 50, 700, 300), _row(200, 40, 300, ''), _row(300, 10, 300, 0),
            _row(100, 40, 100, 0)]
    p = gg(read_scheme(rows, [], [], None))
    assert p == {(400.0, 200.0): 40.0, (400.0, 300.0): 10.0}
    p = gg(read_scheme(rows, [], [], None, pace=[_row(200.01, 39, 300.1, 100)]))
    assert p[(200.0, 100.0)] == 40.0 and p[(400.0, 100.0)] == 40.0
    # but not one that does not fit the energy of the gamma ray
    p = gg(read_scheme(rows, [], [], None, pace=[_row(200.01, 39, 300.1, 10)]))
    assert p == {(400.0, 200.0): 40.0, (400.0, 300.0): 10.0}


def test_gamma_ray_listed_at_two_places():
    """300 keV fits two places and has its whole intensity, 20, at both: it
    is shared, and its pairs add up to one line. The parts of a divided line
    stay as they are."""
    rows = [_row(300, 20, 500, 200), _row(300, 20, 300, 0),
            _row(200, 60, 200, 0)]
    s = read_scheme(rows, [], [], None)
    assert sorted((t.e, t.i) for t in s.t) == [(200.0, 60.0), (300.0, 10.0),
                                               (300.0, 10.0)]
    assert gg(s) == {(300.0, 200.0): pytest.approx(10.0)}
    assert gg(read_scheme(rows, [], [], None, flags=[(300.0, '@')])) == {
        (300.0, 200.0): pytest.approx(20.0)}
    # listings that differ slightly take the values that are stored
    rows[1].update(energy='300.1', intensity='22')
    assert gg(read_scheme(rows, [], [], None,
                          flags=[(300.0, '&'), (300.1, '&')])) == {
        (300.05, 200.0): pytest.approx(10.5)}
    assert gg(read_scheme(rows, [], [], None)) == {
        (300.0, 200.0): pytest.approx(20.0)}


def test_mean_positron_energy():
    # 18F, 22Na and 68Ga in LiveChart
    for end, z, mean in ((633.4, 8, 249.8), (546.6, 10, 216.0),
                         (1890.0, 30, 836.0)):
        assert positron_mean(end, z) == pytest.approx(mean, rel=0.01)


def test_positron_endpoint():
    # 22Na: capture energy 1567.8 keV
    assert positron_endpoint(215.6, 1567.8, 1568.0, 10) == \
        pytest.approx(545.8)
    # 84Rb: the field holds the end point itself, or an energy too low
    assert positron_endpoint(758.5, 1657.8, 2680.4, 36) == \
        pytest.approx(1658.4)
    assert positron_endpoint(340.5, 781.5, 1798.785, 36) == \
        pytest.approx(776.785)
    # 32Cl: too low by 20%
    assert positron_endpoint(2143.9, 4750.0, 5680.3, 16) == \
        pytest.approx(4658.3)
    # a mean energy that fits neither, or none, leaves the listed one
    assert positron_endpoint(147.0, 1104.0, 1101.5, 36) == pytest.approx(82.0)
    assert positron_endpoint(None, 1104.0, 3000.0, 36) == pytest.approx(82.0)
    assert positron_endpoint(100.0, None, None, 36) is None


if __name__ == '__main__':
    sys.exit(pytest.main([__file__, '-q']))
