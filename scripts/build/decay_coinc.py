"""Add the coincidences table to decay.db.

The table lists, for each parent state, the pairs of photons that are
emitted together and their number per 100 decays. It is the input for
true-coincidence-summing corrections. The rows of a line give its loss
(summing out); the pairs whose energies add up to the line give its gain
(summing in).

The pairs are calculated from the LiveChart level scheme of each decay: the
levels each gamma ray connects, the intensities and conversion coefficients,
the half-lives of the levels, and the electron-capture and positron feeding
of each level. For a decay whose placed gamma rays have no intensity in
LiveChart, the gamma rays come from paceENSDF if it has them. The K
fluorescence yields and K binding energies always come from paceENSDF.

    coincidences(isotope TEXT, isomer TEXT, energy REAL,
                 coinc_energy REAL, coinc_type TEXT,
                 intensity REAL, unc_intensity REAL)

Method: I is the intensity of a gamma ray and cc its conversion coefficient.
A level decays by a given transition with probability I (1 + cc) / N, where N
is the sum of I (1 + cc) over all transitions from that level. The
probability of reaching a lower level is the product of these along a path,
summed over all paths. The pair intensities are then:

- gamma & gamma: I_1, times the probability of reaching the start level of
  the second gamma ray from the end level of the first, times I_2 / N for
  that start level.
- gamma & 511 keV: I, times the share of the arrivals at the gamma ray's
  start level that began with a positron, times two photons.
- gamma & K x-ray: the K vacancies that electron capture and K conversion
  leave in the same cascade, before or after the gamma ray, times the K
  fluorescence yield. The K lines share this in proportion to their stored
  intensities or, if none are stored, to the paceENSDF atomic data.

A level with a half-life above 1 us (ISOMER_HALFLIFE_CUT_S) ends a cascade:
the photons before and after it do not arrive together. Photons of the
cascade that starts at such a level still form pairs with each other.

Conventions:

- isotope and isomer are the names in the radiation tables, and energies are
  the gammas-table energies of the same state.
- Every pair is stored in both orders, a pair of equal energies once. Pairs
  with the same energies are summed.
- coinc_type is 'g' (gamma & gamma), 'XR' (gamma & K x-ray) or '511'.
  X-rays are not paired with x-rays or 511 keV.
- A gamma & 511 keV pair counts both annihilation photons, as the radiation
  tables do. The pair (511, 511) has the intensity I_511 / 2, one
  annihilation per positron.
- Only gamma & gamma pairs have an uncertainty.
- Rows below 1e-4 percent (THRESHOLD_PCT) are dropped.

Usage: python3 decay_coinc.py       # appends to build/decay.db
"""
import re
import sqlite3
import sys
from collections import Counter
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from common import BUILD_DIR
from decay import (_rad_label, fnum, is_placed, level_token, line_of,
                   load_nubase, match_state, rad_rows, read_levels, state_universe,
                   states_of)
from repeated import gamma_listings, load_flags

THRESHOLD_PCT = 1e-4
# A level slower than ~1 us breaks the prompt coincidence. The 1 us value is a
# detector-class assumption (HPGe-scale resolving times), not a universal
# physical threshold: for a level near the resolving time the prompt/delayed
# boundary is detector-dependent.
ISOMER_HALFLIFE_CUT_S = 1e-6
LEVEL_KEV = 1.0          # feeding rows name their level rounded, to 1 keV
LEVEL_MAX_KEV = 5.0
# an end level fits a gamma ray if the level energies differ by its energy
# within this; that of 570 keV of 212Po m1 is 18 keV off
END_KEV = 25.0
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
    maps a level to its (beta-plus, electron-capture) intensities, exits a
    level to the next one where its only transition has no intensity."""

    def __init__(self, transitions, half_lives=(), feed=(), exits=()):
        self.t = list(transitions)
        self.feed = dict(feed)
        half_lives = dict(half_lives)
        # a slow level can decay in another way than by its one transition
        self.exits = {a: b for a, b in dict(exits).items() if
                      (half_lives.get(a) or 0.0) <= ISOMER_HALFLIFE_CUT_S}
        self.levels = sorted({t.a for t in self.t} | {t.b for t in self.t}
                             | set(self.exits) | set(self.exits.values()),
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
            elif lv in self.exits:
                p[self.exits[lv]] = p.get(self.exits[lv], 0.0) + x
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
    transition energy approaches the K binding energy b_k [keV]. The ratio of
    outer-shell to K capture is a constant factor times the ratio of the
    squared neutrino energies, as for an allowed transition. `vacancies` is
    the total number of K vacancies per 100 decays that capture leaves. The
    factor is fitted to it if a value between 0.05 and 0.5 fits; otherwise it
    is OUTER_TO_K."""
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
    """{(Z, A, parent level [keV], label): gamma rows} from the paceENSDF
    records, with the column names of the LiveChart files. They replace the
    rows of a decay for which LiveChart gives no intensities."""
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


daughter_levels = lru_cache(maxsize=None)(read_levels)


def level_key(token):
    e, band = level_token(token)
    return None if e is None else (band, e)


def same_level(token, levels, start=None, e_gamma=None):
    """The one of `levels` that a level token names. The files round one
    level differently from row to row (474.059 and 474.06). They also leave
    out the band letter of some final levels. Such a level is in the band of
    the `start` level if the two level energies differ by the energy of the
    gamma ray."""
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


def level_half_life(lv, level_list):
    """Half-life [s] of a level from the level list of the daughter: that of
    the nearest level within LEVEL_KEV, or within the uncertainty of the
    listed energy, up to LEVEL_MAX_KEV."""
    near = [x for x in level_list
            if x['shift'] == lv[0] and x['energy'] is not None
            and abs(x['energy'] - lv[1]) < max(
                LEVEL_KEV, min(x['unc_energy'] or 0.0, LEVEL_MAX_KEV))]
    if not near:
        return None
    return min(near, key=lambda x: abs(x['energy'] - lv[1]))['hl_sec']


def missing_end(e, a, pace):
    """End level of a gamma ray that LiveChart lists without one: that of
    the paceENSDF row of the same gamma ray, or else a level of its own, so
    that the gamma ray still counts among the decays of its start level."""
    for r in pace:
        start = level_key(r['start_level_energy'])
        end = level_key(r['end_level_energy'])
        if abs(fnum(r['energy']) - e) < 0.05 and start and end \
                and abs(start[1] - a[1]) < LEVEL_KEV \
                and abs(start[1] - end[1] - e) < END_KEV:
            co_report['end_from_pace'] += 1
            return r['end_level_energy']
    co_report['end_unknown'] += 1
    return None


def read_scheme(g_rows, e_rows, bp_rows, b_k, daughter_levels=(), pace=(),
                flags=()):
    """The Scheme of one (state, decay) from its LiveChart rows, completed
    from the level list of the daughter (half-lives) and the paceENSDF rows
    of the decay (end levels). The intensity of a gamma ray listed at several
    places (`flags`, see gamma_listings) is shared equally between them."""
    ts, half_lives, seen, blank, shared = [], {}, set(), {}, {}
    starts = {level_key(r.get('start_level_energy')) for r in g_rows} - {None}
    starts.add(('', 0.0))
    placed = [r for r in g_rows if is_placed(r)]
    listings = dict(zip(map(id, placed),
                        gamma_listings(map(line_of, placed), flags)))
    for r in g_rows:
        a = level_key(r.get('start_level_energy'))
        e = fnum(r.get('energy'))
        if a is None or e is None:
            continue
        i = fnum(r.get('intensity'))
        half_lives[a] = half_lives.get(a) or fnum(r.get('start_level_hl'))
        end = r.get('end_level_energy') or ''
        if not end.strip() and i:
            end = missing_end(e, a, pace)
            b = ('unknown', a[1] - e) if end is None \
                else same_level(end, starts, a, e)
        else:
            b = same_level(end, starts, a, e)
        if b is None or (e, a, b) in seen:
            continue
        if a[1] <= b[1]:
            co_report['level_order'] += 1
            continue
        if not i:
            blank.setdefault(a, set()).add(b)
            continue
        seen.add((e, a, b))
        x = listings[id(r)]
        ts.append(Transition(e, x.i, a, b,
                             fnum(r.get('conversion_coeff')) or 0.0, u=x.u))
        if x.places > 1:
            shared.setdefault((x.e, x.i), []).append(ts[-1])
    places = {id(t): len(same) for same in shared.values() for t in same}
    for t in ts:
        n = places.get(id(t), 1)
        t.i, t.u = t.i / n, None if t.u is None else t.u / n
    for lv, hl in half_lives.items():
        if hl is None:
            half_lives[lv] = level_half_life(lv, daughter_levels)
    left = {t.a for t in ts}
    exits = {a: min(b) for a, b in blank.items()
             if a not in left and len(b) == 1}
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
    for (e, _), same in shared.items():   # the energy that is stored
        for t in same:
            t.e = e
    feed = {}
    levels = left | {t.b for t in ts} | set(exits) | set(exits.values())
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
    return Scheme(ts, half_lives, feed, exits)


def pair_uncertainty(p, scheme, t, v):
    """Uncertainty of a gamma-gamma pair from those of the two intensities.
    The relative uncertainty of the second is multiplied by 1 - s, where s is
    the share of its transition in the decays of its level: the only
    transition from a level always follows, whatever its intensity. None if
    neither intensity has an uncertainty."""
    if t.u is None and v.u is None:
        return None
    share = v.i * (1.0 + v.cc) / scheme.total[v.a]
    return p * (((t.u or 0.0) / t.i) ** 2
                + ((1.0 - share) * (v.u or 0.0) / v.i) ** 2) ** 0.5


def limited(p, *lines):
    """The pair intensity `p`, limited by its lines: a pair cannot occur more
    often than either of them. An excess of up to twice the uncertainty of
    the line's intensity is scatter of the evaluated values, so the pair
    takes the intensity of the line. A larger excess stays, as a sign that
    the data of the line are inconsistent."""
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
            # the paceENSDF key has no band letter, so it cannot name the
            # state of a band or one that shares its offset
            alone = not st[3] and not any(
                o is not st and not o[3] and abs(o[2] - st[2]) < 1.0
                for o in states)
            pace = recovered.get((z, a, round(st[2], 1), lab), []) \
                if alone else []
            n_d = fnum(g[0].get('d_n'))
            daughter = [] if z_d is None or n_d is None else daughter_levels(
                int(z_d + n_d), (g[0].get('d_symbol') or '').strip())
            if not any(fnum(x.get('intensity')) for x in g
                       if (x.get('start_level_energy') or '').strip()):
                if pace:
                    g = pace
                    co_report['levels_from_pace'] += 1
            scheme = read_scheme(g, e, bp, atom and atom[1], daughter, pace,
                                 load_flags().get(base, ()))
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
    print(f'  decays with a level scheme: {co_report["schemes"]}')
    print(f'  decays with gamma rays from paceENSDF: '
          f'{co_report["levels_from_pace"]}')
    print(f'  gamma rays without an end level in LiveChart: '
          f'{co_report["end_from_pace"]} completed from paceENSDF, '
          f'{co_report["end_unknown"]} left without one')
    print(f'  K-capture share fitted to the stored x-rays: '
          f'{co_report["k_share_from_xrays"]} decays; default share: '
          f'{co_report["k_share_default"]}')
    print(f'  pair intensities reduced to that of a line: '
          f'{co_report["pairs_limited"]}; gamma rays skipped because they '
          f'do not lead to a lower level: {co_report["level_order"]}')
    con.close()


if __name__ == '__main__':
    main()
