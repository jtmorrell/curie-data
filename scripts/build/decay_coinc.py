"""Add the coincidences table to decay.db.

Per parent state: the probability per 100 decays that a pair of photons
is emitted together — the input for true-coincidence-summing corrections
(summing-out via the rows keyed on the line being corrected, summing-in
via a self-join on pair energies). The pairs are calculated from the level
scheme of each decay, as LiveChart gives it: the levels each gamma ray
connects, the intensities and conversion coefficients, the half-lives of
the levels, and the electron-capture and positron feeding of each level.

    coincidences(isotope TEXT, isomer TEXT, energy REAL,
                 coinc_energy REAL, coinc_type TEXT,
                 intensity REAL, unc_intensity REAL)

Method: a level emits transition t with probability I_t (1 + cc_t) / N, N
the sum over the transitions that leave it, and reaches a lower level by
the products of these along each path. Then

- gamma & gamma: I_1 times the probability of reaching the level of the
  second gamma ray from the final level of the first, times the emission
  probability I_2 / N of the second there;
- gamma & 511 keV: I_gamma times the share of the arrivals at its level
  that began with a positron, times two photons;
- gamma & K x-ray: the K fluorescence yield times the K vacancies that
  capture and K conversion leave before and after the gamma ray, shared
  among the K lines as their stored intensities.

A level slower than ISOMER_HALFLIFE_CUT_S ends a cascade, since the photons
before and after it do not arrive together. The two photons that leave such
a level one after the other are a pair like any other.

Conventions: keying matches the radiation tables, and energies are the
gammas-table energies of the same state; every pair is stored under both
orderings, a pair of equal energies once, and pairs of the same energies
sum. coinc_type is 'g', 'XR' or '511'. A 511 pair counts both annihilation
photons, as the radiation tables do; the (511, 511) self-pair carries
I_511 / 2, one annihilation per positron. Rows below 1e-4 percent are
dropped (build parameter). X-rays are not paired with x-rays or 511 keV.

Usage: python3 decay_coinc.py       # appends to build/decay.db
"""
import re
import sqlite3
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import BUILD_DIR
from decay import (_rad_label, fnum, level_token, load_nubase, match_state,
                   rad_rows, state_universe, states_of)

THRESHOLD_PCT = 1e-4
# A level slower than ~1 us breaks the prompt coincidence. The 1 us value is a
# detector-class assumption (HPGe-scale resolving times), not a universal
# physical threshold: for a level near the resolving time the prompt/delayed
# boundary is detector-dependent.
ISOMER_HALFLIFE_CUT_S = 1e-6
LEVEL_KEV = 1.0          # feeding rows name their level rounded, to 1 keV
TWO_ME_KEV = 1022.0
# L-and-higher to K capture ratio per squared energy ratio, for a decay
# whose stored x-rays do not give it
OUTER_TO_K = 0.15

MODE_LABEL = {'betaMinusDecay': 'B', 'electronCaptureBetaPlusDecay': 'E',
              'alphaDecay': 'A'}

co_report = Counter()


class Transition:
    """A placed gamma ray: levels a -> b, intensity i per 100 decays,
    total and K conversion coefficients cc and k."""
    __slots__ = ('e', 'i', 'u', 'a', 'b', 'cc', 'k')

    def __init__(self, e, i, a, b, cc=0.0, k=0.0, u=None):
        self.e, self.i, self.a, self.b = e, i, a, b
        self.cc, self.k, self.u = cc, k, u


class Scheme:
    """The level scheme of one decay. Levels are (band, energy) keys; feed
    maps a level to its (beta-plus, electron-capture) intensities."""

    def __init__(self, transitions, half_lives=(), feed=()):
        self.t = list(transitions)
        self.feed = dict(feed)
        half_lives = dict(half_lives)
        self.levels = sorted({t.a for t in self.t} | {t.b for t in self.t},
                             key=lambda lv: -lv[1])
        self.slow = {lv for lv in self.levels
                     if (half_lives.get(lv) or 0.0) > ISOMER_HALFLIFE_CUT_S}
        self.out = {lv: [] for lv in self.levels}
        for t in self.t:
            self.out[t.a].append(t)
        self.total = {lv: sum(t.i * (1.0 + t.cc) for t in ts)
                      for lv, ts in self.out.items()}
        self.prompt = {lv: self._descend(lv, True) for lv in self.levels}
        arrive = Counter()
        for lv, (bp, ec) in self.feed.items():
            for low, p in self._descend(lv, False).items():
                arrive[low] += (bp + ec) * p
        # arrivals per 100 decays: the larger of what comes in by the
        # feeding and what goes out, as the evaluated balance is not exact
        self.arrivals = {lv: max(arrive[lv], self.total[lv])
                         for lv in self.levels}

    def _descend(self, start, prompt):
        """{level: probability} of reaching each level from `start`, itself
        included; `prompt` leaves out what lies at or below a slow level."""
        p = {start: 1.0}
        reached = {}
        for lv in self.levels:            # from the highest level down
            x = p.get(lv)
            if not x or (prompt and lv in self.slow):
                continue
            reached[lv] = x
            if self.total[lv] > 0:
                for t in self.out[lv]:
                    p[t.b] = p.get(t.b, 0.0) \
                        + x * t.i * (1.0 + t.cc) / self.total[lv]
        return reached

    def gamma_gamma(self):
        """(upper, lower, intensity) of every pair of transitions."""
        for t in self.t:
            for lv, p in self.prompt[t.b].items():
                for v in self.out[lv]:
                    yield t, v, t.i * p * v.i / self.total[lv]

    def _share(self, level, source):
        """Share of the arrivals at `level` that come promptly from a
        `source` {level: intensity}."""
        if not self.arrivals[level]:
            return 0.0
        return sum(x * self.prompt[lv].get(level, 0.0)
                   for lv, x in source.items()) / self.arrivals[level]

    def gamma_511(self):
        source = {lv: bp for lv, (bp, _) in self.feed.items()}
        for t in self.t:
            yield t, 2.0 * t.i * self._share(t.a, source)

    def gamma_vacancy(self, k_capture):
        """(transition, K vacancies in coincidence with its gamma ray);
        k_capture maps a level to its K-capture intensity."""
        for t in self.t:
            before = self._share(t.a, k_capture)
            for v in self.t:
                if v.k:
                    before += v.i * v.k \
                        * self.prompt[v.b].get(t.a, 0.0) / self.arrivals[t.a]
            after = sum(p * v.i * v.k / self.total[lv]
                        for lv, p in self.prompt[t.b].items()
                        for v in self.out[lv])
            yield t, t.i * (before + after)


def k_capture(feed, q, b_k, vacancies=None):
    """{level: K-capture intensity}. The share of K capture falls as the
    transition energy approaches the K binding energy b_k [keV], as the
    squared neutrino energies of an allowed transition; `vacancies`, the K
    vacancies per 100 decays that capture leaves in all, sets the
    outer-shell share when it can be met."""
    def shares(outer):
        out = {}
        for lv, (_, ec) in feed.items():
            ek = q - lv[1] - b_k
            if ec > 0 and ek > 0:
                out[lv] = ec / (1.0 + outer * ((ek + 0.85 * b_k) / ek) ** 2)
        return out
    lo, hi = 0.05, 0.5
    if vacancies and sum(shares(hi).values()) < vacancies \
            < sum(shares(lo).values()):
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if sum(shares(mid).values()) > vacancies:
                lo = mid
            else:
                hi = mid
        co_report['k_share_from_xrays'] += 1
        return shares(lo)
    if sum(ec for _, ec in feed.values()) > 0:
        co_report['k_share_default'] += 1
    return shares(OUTER_TO_K)


def load_pace():
    import contextlib
    import io
    import paceENSDF
    with contextlib.redirect_stdout(io.StringIO()):
        return paceENSDF.ENSDF().load_pace()


def pace_rows(data):
    """{(Z, A, parent level [keV], label): gamma rows}, in the columns of
    the LiveChart files, for the datasets LiveChart gives no intensity."""
    out = {}
    for d in data:
        e_par, band = level_token(str(d.get('parentDecayLevelEnergy') or 0.0))
        if d['datasetID'] != 'GG' or e_par is None or band:
            continue
        key = (d['parentZ'], d['parentA'], round(e_par, 1),
               MODE_LABEL[d['decayMode']])
        out.setdefault(key, [
            {'energy': str(g['gammaEnergy']),
             'intensity': str(g['absoluteGammaIntensity'] or ''),
             'unc_i': str(g['dAbsoluteGammaIntensity'] or ''),
             'start_level_energy': str(g['levelEnergyInitial']),
             'end_level_energy': str(g['levelEnergyFinal']),
             'start_level_hl': str(g['levelHalfLifeConverted'] or ''),
             'conversion_coeff': str(g['internalConversionCoefficient'] or '')}
            for g in d['decaySingles']])
    return out


def k_shells(data):
    """{Z: (K fluorescence yield, K binding energy [keV], {energy: share})}
    from the atomic data of the paceENSDF records."""
    out = {}
    for d in data:
        if d['datasetID'] != 'GX' or d['daughterZ'] in out:
            continue
        x = d['XrayBranchingRatios'][0]
        lines = {}
        for name in ('alpha1', 'alpha2', 'alpha3', 'beta1', 'beta2', 'beta3'):
            e, w = x.get(f'energyK{name}'), x.get(f'K{name}BR')
            if e and w:
                lines[e] = lines.get(e, 0.0) + w
        w = sum(lines.values())
        if w > 0:
            out[d['daughterZ']] = (
                w, d['bindingEnergies'][0]['KsubshellBindingEnergy'],
                {e: v / w for e, v in lines.items()})
    return out


def level_key(token):
    e, band = level_token(token)
    return None if e is None else (band, e)


def same_level(token, levels, start=None, e_gamma=None):
    """The one of `levels` that a level token names. The files round one
    level differently from row to row (474.059 and 474.06) and leave out the
    band letter of some final levels: for these the band of the `start`
    level holds if the difference is the energy of the gamma ray."""
    lv = level_key(token)
    if lv is None:
        return None
    digits = re.search(r'\.(\d+)', token)
    tol = max(0.05, 10.0 ** -(len(digits.group(1)) if digits else 0))
    bands = [lv[0]]
    if start and start[0] and not lv[0] \
            and abs(start[1] - lv[1] - e_gamma) < LEVEL_KEV:
        bands.insert(0, start[0])
    for band in bands:
        near = [x for x in levels
                if x[0] == band and abs(x[1] - lv[1]) <= tol]
        if near:
            return min(near, key=lambda x: abs(x[1] - lv[1]))
    return bands[0], lv[1]


def read_scheme(g_rows, e_rows, bp_rows, b_k, table):
    """The Scheme of one (state, decay) from its LiveChart rows. `table`
    holds the gammas-table intensities, for lines the file lists without."""
    ts, half_lives, seen = [], {}, set()
    starts = {level_key(r.get('start_level_energy')) for r in g_rows} - {None}
    starts.add(('', 0.0))
    for r in g_rows:
        a = level_key(r.get('start_level_energy'))
        e = fnum(r.get('energy'))
        if a is None or e is None:
            continue
        b = same_level(r.get('end_level_energy'), starts, a, e)
        if b is None:
            continue
        i = fnum(r.get('intensity')) or table.get(e)
        if not i or (e, a, b) in seen:
            continue
        if a[1] <= b[1]:
            co_report['level_order'] += 1
            continue
        seen.add((e, a, b))
        half_lives[a] = fnum(r.get('start_level_hl'))
        ts.append(Transition(e, i, a, b,
                             fnum(r.get('conversion_coeff')) or 0.0,
                             u=fnum(r.get('unc_i'))))
    if b_k:
        for r in e_rows:
            if (r.get('type') or '').strip() != 'CE' \
                    or (r.get('shell') or '').strip() != 'K':
                continue
            ek, ik = fnum(r.get('energy')), fnum(r.get('intensity'))
            near = [t for t in ts if ek is not None
                    and abs(t.e - ek - b_k) < 0.3]
            if not ik or not near:
                continue
            d = min(abs(t.e - ek - b_k) for t in near)
            near = [t for t in near if abs(t.e - ek - b_k) < d + 1e-6]
            w = sum(t.i * (t.cc or 1e-9) for t in near)
            for t in near:                # one K line for equal energies
                t.k += ik * (t.cc or 1e-9) / w
    feed, levels = {}, {t.a for t in ts} | {t.b for t in ts}
    for r in bp_rows:
        lv = level_key(r.get('daughter_level_energy'))
        if lv is None:
            continue
        near = [x for x in levels
                if x[0] == lv[0] and abs(x[1] - lv[1]) < LEVEL_KEV]
        if not near:
            continue
        lv = min(near, key=lambda x: abs(x[1] - lv[1]))
        bp, ec = feed.get(lv, (0.0, 0.0))
        feed[lv] = (bp + (fnum(r.get('intensity_beta')) or 0.0),
                    ec + (fnum(r.get('intensity_ec')) or 0.0))
    return Scheme(ts, half_lives, feed)


def pair_uncertainty(p, scheme, t, v):
    """Uncertainty of a gamma-gamma pair from those of the two intensities;
    that of the second enters by the share it has not in its level."""
    if t.u is None and v.u is None:
        return None
    share = v.i * (1.0 + v.cc) / scheme.total[v.a]
    return p * (((t.u or 0.0) / t.i) ** 2
                + ((1.0 - share) * (v.u or 0.0) / v.i) ** 2) ** 0.5


def limited(p, *lines):
    """A pair cannot occur more often than either of its lines. An excess
    within twice the uncertainty of the line's intensity is the scatter of
    the evaluated values, and the pair takes the intensity of the line; a
    larger one stays, and marks the line as inconsistent."""
    for t in lines:
        if t.i < p <= t.i + 2.0 * (t.u or 0.0):
            co_report['pairs_limited'] += 1
            p = t.i
    return p


def stored_lines(con):
    """{(isotope, isomer, label): (gammas, K x-rays, annihilation)}, the
    first two as {energy: intensity}."""
    out = {}
    for iso, isomer, lab, e, i, notes in con.execute(
            'SELECT isotope, isomer, decay_mode, energy, intensity, notes '
            'FROM gammas'):
        rec = out.setdefault((iso, isomer, lab), [{}, {}, 0.0])
        if notes == 'Annihil.':
            rec[2] += i
        elif (notes or '').startswith('XR k'):
            rec[1][e] = rec[1].get(e, 0.0) + i
        elif not notes:
            rec[0][e] = rec[0].get(e, 0.0) + i
    return out


def state_pairs(scheme, atom, k_lines, q, i511):
    """[(e1, e2, type, intensity, uncertainty)] of one decay, one ordering
    of each pair."""
    out = [(t.e, v.e, 'g', limited(p, t, v),
            pair_uncertainty(p, scheme, t, v))
           for t, v, p in scheme.gamma_gamma()]
    if i511 > 0:
        out += [(t.e, 511.0, '511', p, None) for t, p in scheme.gamma_511()]
    if atom:
        w_k, b_k, lines = atom
        total = sum(k_lines.values())
        converted = sum(t.i * t.k for t in scheme.t)
        if total > 0:
            lines = {e: i / total for e, i in k_lines.items()}
        capture = k_capture(scheme.feed, q, b_k,
                            total / w_k - converted if total > 0 else None)
        for t, n in scheme.gamma_vacancy(capture):
            out += [(t.e, e, 'XR', w_k * n * s, None)
                    for e, s in lines.items()]
    return out


def main():
    con = sqlite3.connect(BUILD_DIR / 'decay.db')
    con.execute('DROP TABLE IF EXISTS coincidences')
    con.execute('CREATE TABLE coincidences (isotope TEXT, isomer TEXT, '
                'energy REAL, coinc_energy REAL, coinc_type TEXT, '
                'intensity REAL, unc_intensity REAL)')
    stored = stored_lines(con)
    data = load_pace()
    atoms, recovered = k_shells(data), pace_rows(data)
    identities, _, iso_rows = state_universe(load_nubase())

    rows = {}                             # key -> [intensity, variance]

    def add(iso, isomer, e1, e2, typ, p, u):
        for key in {(iso, isomer, e1, e2, typ), (iso, isomer, e2, e1, typ)}:
            acc = rows.setdefault(key, [0.0, 0.0])
            acc[0] += p
            acc[1] += (u or 0.0) ** 2

    for a, z, symbol, r in identities:
        base = f'{a}{symbol.upper()}'
        states = states_of(r, iso_rows[(a, z)])
        sets = {}                         # (state, decay) -> rows per file
        for n, fname in enumerate(('decay_rads_g.csv', 'decay_rads_e.csv',
                                   'decay_rads_bp.csv')):
            for row in rad_rows(a, symbol, fname):
                st = match_state(row, states)
                if st is not None:
                    key = (st, (row.get('decay') or '').strip())
                    sets.setdefault(key, ([], [], []))[n].append(row)
        for (st, decay), (g, e, bp) in sets.items():
            lab = _rad_label(decay)
            gammas, k_lines, i511 = stored.get((base, st[0], lab),
                                               ({}, {}, 0.0))
            if not g or not gammas:
                continue
            z_d = fnum(g[0].get('d_z'))
            atom = atoms.get(int(z_d)) if z_d is not None else None
            q = (fnum(g[0].get('q')) or 0.0) + st[1] * 1000.0
            if not any(fnum(x.get('intensity')) for x in g
                       if (x.get('start_level_energy') or '').strip()):
                g = recovered.get((z, a, round(st[2], 1), lab), g)
                co_report['levels_from_pace'] += 1
            scheme = read_scheme(g, e, bp, atom and atom[1], gammas)
            if not scheme.t:
                continue
            co_report['schemes'] += 1
            for e1, e2, typ, p, u in state_pairs(scheme, atom, k_lines, q,
                                                 i511):
                add(base, st[0], e1, e2, typ, p, u)
    for (iso, isomer, lab), (_, _, i511) in stored.items():
        if i511 > 0:
            add(iso, isomer, 511.0, 511.0, '511', i511 / 2.0, None)

    kept = {k: v for k, v in rows.items() if v[0] >= THRESHOLD_PCT}
    con.executemany(
        'INSERT INTO coincidences VALUES (?,?,?,?,?,?,?)',
        sorted((*k, v[0], v[1] ** 0.5 if v[1] > 0 else None)
               for k, v in kept.items()))
    # the table is ~20x larger than the radiation tables; the summing
    # queries key on (isotope, isomer, energy)
    con.execute('CREATE INDEX idx_coinc ON coincidences '
                '(isotope, isomer, energy)')
    con.commit()

    co60 = con.execute(
        'SELECT intensity, unc_intensity FROM coincidences WHERE '
        "isotope='60CO' AND isomer='g' AND ABS(energy-1173.228)<0.1 AND "
        "ABS(coinc_energy-1332.492)<0.1 AND coinc_type='g'").fetchone()
    print(f'coincidences: {len(kept)} rows; {len(rows) - len(kept)} below '
          f'the threshold dropped')
    print(f'  60CO 1173&1332 anchor: {co60} (expect ~99.83)')
    print(f'  {dict(co_report)}')
    con.close()


if __name__ == '__main__':
    main()
