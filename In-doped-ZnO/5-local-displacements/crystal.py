"""Geometry of the 32-atom Zn15InO16 cell: periodic neighbours, alignment of two structures, log checks."""
import itertools
import math
from pathlib import Path
import re

A_LENGTH, C_LENGTH = 6.576396956, 10.535107010   # angstrom
RY_TO_MEV = 13605.693123
IDS = range(1, 33)                               # Zn 1-15, O 16-31, In 32
OXYGEN = range(16, 32)
INDIUM = 32
PSEUDO = ('Zn_pbe_v1.uspp.F.UPF', 'O.pbe-n-kjpaw_psl.0.1.UPF', 'In.pbe-dn-rrkjus_psl.0.2.2.UPF')


def need(ok, message):
    if not ok:
        raise SystemExit('CHECK: ' + message)


def element(i):
    return 'Zn' if i < 16 else 'O' if i < 32 else 'In'


# ---------- vectors in the hexagonal cell ----------
def subtract(u, v):
    return tuple(a - b for a, b in zip(u, v))


def add(u, v):
    return tuple(a + b for a, b in zip(u, v))


def length(v):
    return math.sqrt(sum(x * x for x in v))


def to_cartesian(v):
    x, y, z = v
    return (A_LENGTH * (x - y / 2), A_LENGTH * math.sqrt(3) * y / 2, C_LENGTH * z)


def to_fractional(v):
    x, y, z = v
    t = 2 * y / (A_LENGTH * math.sqrt(3))
    return (x / A_LENGTH + t / 2, t, z / C_LENGTH)


def shortest(u, v):
    """Shortest periodic vector from v to u, in angstrom."""
    d = tuple(x - round(x) for x in subtract(u, v))
    images = (to_cartesian(tuple(a + b for a, b in zip(d, t)))
              for t in itertools.product((-1, 0, 1), repeat=3))
    return min(images, key=length)


# ---------- Quantum ESPRESSO inputs ----------
def read_positions(text):
    lines = text.splitlines()
    starts = [n for n, l in enumerate(lines) if re.match(r'\s*ATOMIC_POSITIONS.*crystal', l, re.I)]
    need(len(starts) == 1, 'expected one ATOMIC_POSITIONS crystal block')
    positions = {}
    for i in IDS:
        v = lines[starts[0] + i].split()
        need(v[0] == element(i), 'atom order differs at ID %d' % i)
        positions[i] = tuple(float(x) for x in v[1:4])
    return positions


def positions(case):
    return read_positions(Path(case, 'scf.in').read_text())


def write(name, lines):
    Path(name).write_text('\n'.join(lines) + '\n')


def aligned(p, q):
    """Positions q moved as a whole, so that the average shift of the 32 atoms from p to q is zero."""
    shift = {i: shortest(q[i], p[i]) for i in IDS}
    mean = to_fractional(tuple(sum(v[k] for v in shift.values()) / len(IDS) for k in range(3)))
    return {i: subtract(q[i], mean) for i in IDS}


def final_positions(log):
    """Final coordinates of a completed relaxation."""
    text = Path(log).read_text(errors='replace')
    need('bfgs converged' in text and 'JOB DONE.' in text, log + ' is not a finished relaxation')
    block = text.rsplit('Begin final coordinates', 1)[1].split('End final coordinates', 1)[0]
    return read_positions(block)


def vesta_view(title, p):
    """The same structure shifted so that indium sits at the centre of the cell."""
    a, c = A_LENGTH, C_LENGTH
    lines = ['Zn15InO16  %s   display only | In centred' % title, '1.0', f'{a} 0 0',
             f'{-a / 2} {a * math.sqrt(3) / 2} 0', f'0 0 {c}', 'Zn O In', '15 16 1', 'Direct']
    for i in IDS:
        lines.append('  '.join('%.12f' % ((x + .5) % 1) for x in subtract(p[i], p[INDIUM])))
    return '\n'.join(lines) + '\n'


# ---------- structures ----------
def oxygen_distances(p):
    return {i: length(shortest(p[i], p[INDIUM])) for i in OXYGEN}


# ---------- Quantum ESPRESSO logs ----------
# MD5 codes of the SSSP 1.3.0 files, then of the copies used for B (header text edited, same data).
CHECKSUMS = {
    'Zn_pbe_v1.uspp.F.UPF': ('df62231357ef9e81f77b2b3087fa5675', '406bfb377f418d3e4f2f2a05d0c143cd'),
    'O.pbe-n-kjpaw_psl.0.1.UPF': ('0234752ac141de4415c5fc33072bef88', 'a2a2346b355472eb9f6a1aa2910bda65'),
    'In.pbe-dn-rrkjus_psl.0.2.2.UPF': ('25e7c42c3b55b68f4bf926be2e7201a4', '97ac01d218abd9613808147d1299489a')}


def read_log(case):
    """Energy, forces and run details from one finished fixed-ion calculation."""
    text = Path(case, 'scf.out').read_text(errors='replace')
    need('JOB DONE.' in text, case + ' did not finish')
    done = re.search(r'convergence has been achieved in\s+(\d+)', text)
    need(done, case + ' did not reach electronic convergence')

    def value(label):
        m = re.search(re.escape(label) + r'\s*=\s*([-+.\dEe]+)', text)
        need(m, case + ' log has no ' + label)
        return float(m[1])

    r = {'energy': float(re.search(r'^!\s+total energy\s*=\s*(\S+)', text, re.M)[1]),
         'steps': int(done[1]),
         'electrons': value('number of electrons'),
         'bands': int(value('number of Kohn-Sham states')),
         'kpoints': int(value('number of k points')),
         'wave cutoff': value('kinetic-energy cutoff'),
         'density cutoff': value('charge density cutoff'),
         'smearing': value('width (Ry)'),
         'threshold': value('scf convergence threshold'),
         'pseudo': tuple(re.findall(r'MD5 check sum:\s*(\w+)', text))}
    need(len(r['pseudo']) == 3 and all(m in CHECKSUMS[n] for m, n in zip(r['pseudo'], PSEUDO)),
         case + ' used different pseudopotentials')

    r['forces'] = {}
    for m in re.finditer(r'^\s*atom\s+(\d+)\s+type\s+\d+\s+force\s*=\s*(\S+)\s+(\S+)\s+(\S+)\s*$', text, re.M):
        need(int(m[1]) not in r['forces'], case + ' lists an atom twice')
        r['forces'][int(m[1])] = tuple(float(x) for x in m.groups()[1:])
    need(sorted(r['forces']) == list(IDS) and all(math.isfinite(x) for v in r['forces'].values() for x in v),
         case + ' needs one finite force vector for each of the 32 atoms')

    # The log prints Cartesian positions. They must be the positions in the input.
    p = positions(case)
    for n, name, xyz in re.findall(r'^\s*(\d+)\s+(Zn|O|In)\s+tau\(\s*\d+\)\s*=\s*\(([^)]+)\)', text, re.M):
        printed = to_fractional(tuple(float(x) * A_LENGTH for x in xyz.split()))
        need(name == element(int(n)) and length(shortest(printed, p[int(n)])) < 2e-4,
             case + ' log and input disagree at atom ' + n)

    # Warnings, with the electronic iteration in which each was printed.
    labels = {'eigenvalues not converged': 'eigenvalue not converged yet',
              'reverting to bisection': 'Fermi level found by bisection',
              'SCF correction compared to forces': 'SCF correction large compared with forces',
              'negative rho': 'negative density',
              'IEEE_': 'floating-point flags printed at exit'}
    r['warnings'], step = {}, 'start'
    for line in text.splitlines():
        m = re.search(r'iteration\s*#\s*(\d+)', line)
        if m:
            step = m[1]
        if 'convergence has been achieved' in line:
            step = 'end'
        for sign, label in labels.items():
            if sign in line and step not in r['warnings'].setdefault(label, []):
                r['warnings'][label].append(step)
    return r
