"""Find where the isomeric transitions of an excited state end, if LiveChart
does not show it.

The adopted gamma rays of ENSDF, for the state and the levels below it, give
the share of decays that reaches each lower isomer or the ground state first.
"""
import re
import zipfile

from common import ARCHIVE_ROOT

ENSDF = ARCHIVE_ROOT / 'ensdf' / 'ensdf_260805.zip'
# energy difference allowed for one level: LEVEL_KEV, or the uncertainty that
# ENSDF lists for it up to LEVEL_MAX_KEV
LEVEL_KEV = 1.0
LEVEL_MAX_KEV = 5.0
# an end level found from the gamma energy, which lacks the recoil energy and
# can be uncertain by some keV
END_KEV = 3.0
# beta decay does not compete in a state that lives shorter than this
SHORT_S = 1e-3


def number(s):
    s = s.strip()
    return float(s) if re.fullmatch(r'\d*\.?\d+(E[+-]?\d+)?|\d+\.', s) else None


def level_tolerance(energy, digits):
    """Tolerance [keV] for a level energy such as '18.56' with the uncertainty
    `digits` in its last places."""
    unc = number(digits)
    if unc is None or 'E' in energy:
        return LEVEL_KEV
    unc *= 10.0 ** -len(re.search(r'\.?(\d*)[^\d]*$', energy).group(1)
                        if '.' in energy else '')
    return max(LEVEL_KEV, min(unc, LEVEL_MAX_KEV))


def read_adopted(lines, level_token):
    """{nuclide: levels} from the lines of an ENSDF file. A level is a dict
    of its energy token `e` (offset [keV], band letters), the tolerance `tol`
    [keV] for finding it, its gamma rays `g`
    as (energy, weight, end token) and the decay modes `modes` named for it.
    The weight is the transition intensity, or the photon intensity times
    1 + the conversion coefficient."""
    out, levels, start = {}, None, True
    for ln in lines:
        ln = ln.rstrip('\r\n').ljust(80)
        if not ln.strip():
            levels, start = None, True
        elif start:
            start = False
            if ln[9:39].startswith('ADOPTED LEVELS'):
                levels = out.setdefault(ln[:5].strip().upper(), [])
        elif levels is None:
            continue
        elif ln[5:9] == '  L ':
            levels.append({'e': level_token(ln[9:19]),
                           'tol': level_tolerance(ln[9:19].strip(), ln[19:21]),
                           'g': [], 'modes': {}})
        elif ln[5:9] == '  G ' and levels:
            ri, cc, ti = (number(ln[a:b]) for a, b in
                          ((21, 29), (55, 62), (64, 74)))
            levels[-1]['g'].append((number(ln[9:19]),
                                    ti or (ri or 0.0) * (1.0 + (cc or 0.0)),
                                    None))
        elif ln[5] != ' ' and ln[6] == ' ' and ln[7] == 'L' and levels:
            for m in re.finditer(r'%([A-Z0-9+%-]+)\s*(?:=|>|<|\bAP\b|\b[GL][TE]\b)'
                                 r'\s*([\d.]*)', ln[9:]):
                levels[-1]['modes'][m.group(1).replace('%', '')] = \
                    number(m.group(2))
        elif ln[5] != ' ' and ln[6] == ' ' and ln[7] == 'G' \
                and levels and levels[-1]['g']:
            m = re.search(r'FL=([^$\s]+)', ln[9:])
            if m and level_token(m.group(1))[0] is not None:
                levels[-1]['g'][-1] = levels[-1]['g'][-1][:2] \
                    + (level_token(m.group(1)),)
    return out


def load_adopted(level_token):
    with zipfile.ZipFile(ENSDF) as z:
        lines = (ln for n in sorted(z.namelist())
                 for ln in z.read(n).decode('latin-1').split('\n') + [''])
        return read_adopted(lines, level_token)


def nearest(levels, e, tol=0.0):
    """The level closest to the energy token `e`, within `tol` or the
    tolerance of the level."""
    near = [x for x in levels if x['e'][0] is not None and x['e'][1] == e[1]
            and abs(x['e'][0] - e[0]) < (tol or x['tol'])]
    return min(near, key=lambda x: abs(x['e'][0] - e[0])) if near else None


def shares(levels, state, lower):
    """{name: share} of the decays of the level `state`, by the state they
    reach first. `lower` lists the possible states as (name, energy token).
    The key None holds the share that ends at a level without gamma rays."""
    goal = {id(x): name for name, x in
            ((name, nearest(levels, e)) for name, e in lower) if x}
    known = {}

    def walk(lv):
        if id(lv) in known:
            return known[id(lv)]
        known[id(lv)] = {None: 1.0}       # a loop between bands ends here
        ends = []
        for e, w, end in lv['g']:
            if end is None and e is not None:
                end = (lv['e'][0] - e, lv['e'][1])
            x = end and nearest([x for x in levels if x is not lv], end, END_KEV)
            if x and (x['e'][1] != lv['e'][1] or x['e'][0] < lv['e'][0]):
                ends.append((x, w))
        total = sum(w for _, w in ends)
        if ends and not total:            # no intensities: equal shares
            ends, total = [(x, 1.0) for x, _ in ends], float(len(ends))
        out = {}
        for x, w in ends:
            reached = {goal[id(x)]: 1.0} if id(x) in goal else walk(x)
            for name, s in reached.items():
                out[name] = out.get(name, 0.0) + s * w / total
        known[id(lv)] = out or {None: 1.0}
        return known[id(lv)]

    return walk(state)


def level_of(levels, state):
    """The adopted level of `state`, (name, E_level, offset, band, ...)."""
    ground = nearest(levels, (0.0, ''))
    return nearest([x for x in levels if x is not ground], state[2:4])


def isomer_shares(levels, target, states):
    """{name: share} of the isomeric transitions of `target` that reach each
    of the lower `states` first; empty if less than half can be followed."""
    lv = level_of(levels, target)
    if not lv:
        return {}
    got = shares(levels, lv, [(s[0], s[2:4]) for s in states
                              if s[1] < target[1]])
    found = sum(s for name, s in got.items() if name)
    return {name: s / found for name, s in got.items() if name} \
        if found >= 0.5 else {}


def only_isomeric(levels, target, half_life, named):
    """True if a state without decay data decays only by isomeric transition.
    The modes considered are those in `named` and those of the ENSDF level.
    One of two conditions must hold:
    - the half-life is below SHORT_S, too short for beta decay, and only beta
      decay, electron capture or isomeric transition is named;
    - the state emits gamma rays, and no mode except isomeric transition is
      named."""
    lv = level_of(levels, target)
    others = (set(named) | set(lv['modes'] if lv else ())) - {'IT'}
    if half_life and half_life < SHORT_S:
        return others <= {'B-', 'EC', 'B+', 'EC+B+'}
    return not others and bool(lv and lv['g'])
