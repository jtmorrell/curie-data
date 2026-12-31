"""Find the gamma rays that LiveChart lists more than once in a decay with
their whole intensity.

A gamma ray that fits several places of the level scheme is listed at each of
them. ENSDF marks in column 77 of the gamma record whether each place has the
whole intensity of the line ('&') or a part of its own ('@').
"""
import re
import zipfile
from collections import Counter, namedtuple
from functools import lru_cache

from isomeric import ENSDF

# listings of one line that differ slightly: limits of the energy [keV] and of
# the relative difference of the intensities
SAME_KEV = 0.3
# the same for listings with equal intensities: the energy can be that of the
# level difference at each place
EQUAL_KEV = 2.0
SAME_INTENSITY = 0.1

Listing = namedtuple('Listing', 'e i u places first')


def read_flags(lines):
    """{parent nuclide: [(energy, column 77)]} of the gamma records in the
    decay datasets of an ENSDF file."""
    out, flags, start = {}, None, True
    for ln in lines:
        ln = ln.rstrip('\r\n').ljust(80)
        if not ln.strip():
            flags, start = None, True
        elif start:
            start = False
            m = re.match(r'\s*(\d+)\s*([A-Z]+)\s+\S+\s+DECAY', ln[9:39])
            if m:
                flags = out.setdefault(m.group(1) + m.group(2), [])
        elif flags is not None and ln[5:9] == '  G ':
            try:
                flags.append((float(ln[9:19]), ln[76]))
            except ValueError:            # an energy such as '123+X'
                pass
    return out


@lru_cache(maxsize=None)
def load_flags():
    with zipfile.ZipFile(ENSDF) as z:
        return read_flags(ln for n in sorted(z.namelist()) for ln in
                          z.read(n).decode('latin-1').split('\n') + [''])


def marks(flags, e):
    return {f for x, f in flags if abs(x - e) < 0.02}


def mean(x):
    # without rounding for equal values
    return x[0] if min(x) == max(x) else round(sum(x) / len(x), 10)


def same_line(a, b, flags, unplaced=False):
    """True if two listings (energy, intensity, uncertainty) are one line:
    both are marked '&' in `flags`, the entry of the nuclide in load_flags(),
    and their values differ little. If energy and intensity are equal, they
    are one line unless ENSDF has the line with '@' or, for two places,
    without a mark. `unplaced`: one of them has no level."""
    (e1, i1, u1), (e2, i2, u2) = a, b
    if e1 == e2 and i1 == i2:
        m = marks(flags, e1)
        return not m or bool(m & {'&', '*'}) or unplaced and '@' not in m
    if abs(e1 - e2) <= SAME_KEV + 1e-9:
        near = abs(i1 - i2) <= SAME_INTENSITY * max(i1, i2)
    else:
        near = abs(e1 - e2) <= EQUAL_KEV and (i1, u1) == (i2, u2)
    return near and '&' in marks(flags, e1) and '&' in marks(flags, e2)


def gamma_listings(lines, flags=()):
    """A Listing for each (energy, intensity, uncertainty) of `lines`, the
    placed gamma rays of one decay: the values of the line, the number of
    places that share its intensity, and whether this is its first listing.
    Listings that are one according to same_line() take the mean values."""
    lines = list(lines)
    out = [Listing(*x, 1, True) for x in lines]
    order = sorted((k for k, (e, i, _) in enumerate(lines)
                    if e is not None and i), key=lambda k: lines[k][0])
    done = set()
    for n, k in enumerate(order):
        if k in done:
            continue
        group = [k]
        for j in order[n + 1:]:
            if lines[j][0] - lines[k][0] > EQUAL_KEV:
                break
            if j not in done and same_line(lines[k], lines[j], flags):
                group.append(j)
        if len(group) < 2:
            continue
        done.update(group)
        first = min(group)
        e, i = (mean([lines[j][c] for j in group]) for c in (0, 1))
        u = max((lines[j][2] for j in group if lines[j][2] is not None),
                default=None)
        for j in group:
            out[j] = Listing(e, i, u, len(group), j == first)
    return out


def binding(gammas, electrons):
    """Difference [keV] between the energy of a converted gamma ray and that
    of its electron from one shell: the most frequent one of all pairs."""
    n = Counter(round((g - e) * 100.0) for g in gammas for e in electrons
                if g > e)
    if not n:
        return None
    # rounded energies spread it over neighboring steps of 0.01 keV
    return max(sorted(n), key=lambda k: n[k - 1] + 2 * n[k] + n[k + 1]) / 100.0


def surplus_electrons(rows, lines, listings):
    """{index: intensity} for conversion electrons of repeated gamma rays.
    `rows` are the (shell, energy, intensity) of one decay, `lines` the
    energies of its placed gamma rays as listed and `listings` the result of
    gamma_listings for them. The electrons of a line are listed as often as
    the line: one row takes their mean, the others None."""
    out, shells = {}, {}
    for k, (shell, e, i) in enumerate(rows):
        if e is not None and i:
            shells.setdefault(shell, []).append(k)
    repeated = {}
    for e, x in zip(lines, listings):
        if x.places > 1:
            repeated.setdefault((x.e, x.i), []).append(e)
    if not repeated:
        return out
    for ks in shells.values():
        b = binding([e for e in lines if e is not None],
                    [rows[k][1] for k in ks])
        if b is None:
            continue
        for places in repeated.values():
            near = sorted((k for k in ks if k not in out and any(
                abs(e - b - rows[k][1]) < 0.03 for e in places)),
                key=lambda k: rows[k][2])
            n = len(places)
            if len(near) > n:             # those of another line among them
                near = min((near[j:j + n] for j in range(len(near) - n + 1)),
                           key=lambda g: rows[g[-1]][2] / rows[g[0]][2])
            if len(near) > 1:
                out.update({k: None for k in near})
                out[min(near)] = mean([rows[k][2] for k in near])
    return out
