"""Correct the element and compound tables of ziegler.db and stamp the file.

    python scripts/build/ziegler.py <source.db> <out.db> <generation>

The source is the ziegler.db of the v2 release (sha256 SOURCE_SHA256). The
script writes a copy in which only the entries below differ, and adds the
`_version` table. Stopping-power, ionization and attenuation tables are
unchanged.

References:
- atomic weight: NIST, Atomic Weights and Isotopic Compositions
- densities: NIST, X-Ray Mass Attenuation Coefficients (NISTIR 5632),
  Table 1; gases at 20 C and 1 atm. Br: Royal Society of Chemistry
  periodic table, the liquid at 20 C (NIST lists the vapor)
- Air: the same NIST tables, Table 2, dry air near sea level
- Kapton: NIST STAR, Kapton polyimide film (C22H10N2O5)
- Polyester: NIST Table 2, polyethylene terephthalate (C10H8O4)
- SS_316: carbon (0.079 % by weight), Cr (17.99 %) and Mo (3.00 %) within
  the limits of type 316 (ASTM A240: 0.08, 16 to 18 and 2 to 3 %)
"""
import argparse
import os
import shutil
import sqlite3
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import ELEMENTS, write_version  # noqa: E402
from restamp import sha256_of  # noqa: E402

SOURCE_SHA256 = ('44be2f483ea7c86bd3a71c3098dd2c57'
                 'b343e7165c8a31750df1230dba93d60e')

MASSES = {'Mo': 95.95}  # g/mol

DENSITIES = {  # g/cm3
    'H': 8.375e-5, 'He': 1.663e-4, 'N': 1.165e-3, 'O': 1.332e-3,
    'F': 1.580e-3, 'Ne': 8.385e-4, 'Cl': 2.995e-3, 'Ar': 1.662e-3,
    'Kr': 3.478e-3, 'Xe': 5.485e-3, 'Rn': 9.066e-3,
    'Be': 1.848, 'Ca': 1.55, 'Br': 3.1028, 'Pm': 7.22, 'Ac': 10.07}

COMPOUNDS = {  # density in g/cm3, relative numbers of atoms
    'Air': (1.205e-3, 'C:0.00015,N:0.784423,O:0.210756,Ar:0.004671'),
    'Kapton': (1.42, 'H:10.0,C:22.0,N:2.0,O:5.0'),
    'Polyester': (1.38, 'C:10.0,H:8.0,O:4.0'),
    'SS_316': (7.93, 'Fe:1.2,Cr:0.342,Ni:0.17,Mo:0.0309,Mn:0.018,C:0.0065')}


def _set(con, sql, values):
    changed = con.execute(sql, values).rowcount
    if changed != 1:
        raise ValueError(f'{changed} rows changed for {values}, not 1')


def build(source, out, generation, sha256=SOURCE_SHA256):
    """Write the corrected, stamped copy of source to out and return its
    (sha256, size). Raises ValueError, writing nothing, when source is not
    the file with the given sha256."""
    source, out = Path(source), Path(out)
    if sha256_of(source) != sha256:
        raise ValueError(f'{source}: not the file with sha256 {sha256}')
    tmp = out.with_name(out.name + '.tmp')
    try:
        shutil.copyfile(source, tmp)
        con = sqlite3.connect(tmp)
        try:
            for el, amu in MASSES.items():
                _set(con, 'UPDATE weights SET amu=? WHERE Z=?',
                     (amu, ELEMENTS.index(el)))
            for el, density in DENSITIES.items():
                _set(con, 'UPDATE weights SET density=? WHERE Z=?',
                     (density, ELEMENTS.index(el)))
            for name, (density, atoms) in COMPOUNDS.items():
                _set(con, 'UPDATE compounds SET density=?, weights=? '
                          'WHERE compound=?', (density, atoms, name))
            write_version(
                con, 'ziegler',
                'Andersen-Ziegler stopping powers, NIST attenuation '
                'coefficients, atomic weights, densities and compounds',
                'v2 release; the mass of Mo, 16 densities and 4 compounds '
                'corrected, mostly from NIST tables',
                generation)
            con.commit()
        finally:
            con.close()
        os.replace(tmp, out)
    finally:
        tmp.unlink(missing_ok=True)
    return sha256_of(out), out.stat().st_size


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('source', help='the ziegler.db of the v2 release')
    p.add_argument('out', help='where to write the corrected copy')
    p.add_argument('generation', help='the release tag to stamp, e.g. v2.3')
    args = p.parse_args(argv)
    try:
        digest, size = build(args.source, args.out, args.generation)
    except (OSError, ValueError, sqlite3.Error) as err:
        sys.exit(str(err))
    print(f'{args.out}: sha256 {digest}, {size} bytes')


if __name__ == '__main__':
    main()
