#!/usr/bin/env python3
"""Build structure B, run it in Quantum ESPRESSO and compare it with A and D.

    A = starting structure    relaxed with one sampling point (Gamma) in the previous task
    B = test structure        A with only the chosen atoms moved to their places in D
    D = reference structure   all 32 atoms refined on the 3x3x2 grid

    python3 local.py refs      check A and D
    python3 local.py build     build B with displacement.py, check it, write shifts.csv
    python3 local.py run       run one fixed-ion calculation for B
    python3 local.py test      check the formulas in analysis.py on cases with known answers
    python3 local.py report    apply analysis.py to the logs, write the tables and the plot

The selection rule and the build function are in displacement.py, the formulas are in analysis.py.
"""
import csv
import os
from pathlib import Path
import re
import runpy
import shutil
import subprocess
import sys
import time

sys.dont_write_bytecode = True
import crystal as x
from crystal import need, length

FORCE_LIMIT = 0.001     # Ry/bohr, on every atom
RECOVERY_LIMIT = 90.    # percent of the A to D energy gain
NAMES = {'A': 'starting structure', 'B': 'test structure', 'D': 'reference structure'}
SAME = 1e-7             # Ry/bohr, forces closer than this share a rank

# high, low = two energies in Ry, the result is in meV
def energy_gap(high, low):
    return (high - low) * x.RY_TO_MEV


def load(script, names):
    """Read the functions completed in CLion."""
    try:
        f = runpy.run_path(script)
        return [f[n] for n in names]
    except (OSError, SyntaxError, NameError, KeyError) as err:
        raise SystemExit('CHECK: %s: %s' % (script, err))


def write_table(name, rows):
    with open(name, 'w', newline='') as f:
        csv.writer(f, lineterminator='\n').writerows(rows)


def largest(values, ids):
    """Largest value in a group of atoms and the IDs that share it."""
    top = max(values[i] for i in ids)
    return top, '/'.join(str(i) for i in sorted(ids) if top - values[i] <= SAME)


def chosen_atoms():
    selected, = load('displacement.py', ['selected'])
    try:
        atoms = set(selected(x.oxygen_distances(x.positions('A'))))
    except NameError as err:
        raise SystemExit('CHECK: displacement.py: %s' % err)
    need(atoms and atoms <= set(x.IDS), 'displacement.py must return atom IDs from 1 to 32')
    return atoms


def show_log(case):
    r = x.read_log(case)
    size = {i: length(v) for i, v in r['forces'].items()}
    print('%s, %s' % (case, NAMES[case]))
    print('   energy %.8f Ry | %g electrons | %d bands | %d k points | %d force vectors'
          % (r['energy'], r['electrons'], r['bands'], r['kpoints'], len(size)))
    print('   largest force %.8f Ry/bohr on atom %s | limit %.3f'
          % (*largest(size, x.IDS), FORCE_LIMIT))
    print('   converged at iteration %d, threshold %.0e Ry' % (r['steps'], r['threshold']))
    for label, steps in r['warnings'].items():
        print('   note: %s | iteration %s' % (label, ', '.join(steps)))
    return r


def settings(case):
    """Every word of the input except the 32 position lines."""
    lines = Path(case, 'scf.in').read_text().splitlines()
    start = next(n for n, line in enumerate(lines) if line.startswith('ATOMIC_POSITIONS'))
    return ' '.join(lines[:start + 1] + lines[start + 33:]).split()


def refs():
    p, q = x.positions('A'), x.positions('D')
    print('A = starting structure    relaxed with one sampling point (Gamma)')
    print('B = test structure        A with only a few atoms moved, built in the next step')
    print('D = reference structure   all 32 atoms refined on the 3x3x2 grid')
    print('\n1. Do A and D come from the relaxations?')
    for case, log, now in [('A', 'A/gamma.out', p), ('D', 'refinement/scf.out', q)]:
        end = x.final_positions(log)
        gap = max(length(x.shortest(now[i], end[i])) for i in x.IDS)
        need(gap < 1e-5, case + ' does not match ' + log)
        print('   %s and the last geometry in %s differ by at most %.1e angstrom' % (case, log, gap))
    need(settings('A') == settings('D'), 'A and D inputs differ beyond the positions')
    print('   Same lattice, atom order, pseudopotentials and settings. Only positions differ.')
    print('\n2. Fixed-ion calculations on the 3x3x2 grid')
    a, d = show_log('A'), show_log('D')
    print('   Energy decrease from A to D: %.6f meV per cell' % energy_gap(a['energy'], d['energy']))
    print('\n3. Oxygen atoms nearest to indium 32 in A')
    near = sorted(x.oxygen_distances(p).items(), key=lambda t: t[1])
    for i, r in near[:6]:
        print('   O %d   %.6f angstrom' % (i, r))


def build():
    need(not Path('B/scf.out').exists(), 'B has already been run')
    atoms = chosen_atoms()
    write_b, = load('displacement.py', ['build'])
    try:
        write_b()
    except NameError as err:
        raise SystemExit('CHECK: displacement.py: %s' % err)
    need(Path('B/scf.in').exists(), 'build() in displacement.py did not write B/scf.in')
    p, b, q = x.positions('A'), x.positions('B'), x.positions('D')
    need(settings('B') == settings('A'), 'the settings of B differ from A')
    # one view of each structure for VESTA, named after the structure
    Path('A.vasp').write_text(Path('A/view.vasp').read_text())
    Path('B.vasp').write_text(x.vesta_view('B', b))
    Path('D.vasp').write_text(Path('D/view.vasp').read_text())

    # error: a moved atom must sit relative to indium as in D, every other atom must be where it is in A
    rows = [['ID', 'atom', 'group', 'applied_A', 'error_A', 'dx_A', 'dy_A', 'dz_A',
             'In_dist_A_start', 'In_dist_A_model', 'In_dist_A_refined']]
    moved, error = {}, {}
    for i in x.IDS:
        v = x.shortest(b[i], p[i])
        moved[i] = length(v)
        error[i] = length(x.subtract(x.shortest(b[i], b[x.INDIUM]), x.shortest(q[i], q[x.INDIUM]))) if i in atoms else moved[i]
        values = [moved[i], error[i], *v] + [length(x.shortest(s[i], s[x.INDIUM])) for s in (p, b, q)]
        rows.append([i, x.element(i), 'local' if i in atoms else 'outer'] + ['%.9f' % z for z in values])
    write_table('shifts.csv', rows)

    print('\nAtoms moved:', ', '.join('%s %d' % (x.element(i), i) for i in x.IDS if moved[i] > 1e-6))
    print('Atoms kept at A:', sum(v <= 1e-6 for v in moved.values()))
    print('Largest error in a position: %.1e angstrom' % max(error.values()))
    print('\nIn-O distance (angstrom)     A          B          D')
    for i in sorted(atoms - {x.INDIUM}):
        print('   O %d               %s' % (i, '   '.join('%.6f' % x.oxygen_distances(s)[i] for s in (p, b, q))))
    print('\nSaved B/scf.in, shifts.csv, and A.vasp, B.vasp and D.vasp for VESTA')


def run():
    need(Path('B/scf.in').exists(), 'build B first')
    need(not Path('B/scf.out').exists(), 'B has already been run')
    mpirun, pw = shutil.which('mpirun'), shutil.which('pw.x')
    need(mpirun and pw, 'mpirun or pw.x not found')
    print('mpirun -np 4 pw.x -in scf.in     full log in B/scf.out', flush=True)
    keep = re.compile(r'iteration #|estimated scf accuracy|^!|not converged|bisection|'
                      r'convergence has been|Total force|Error|JOB DONE')
    start = time.monotonic()
    with open('B/scf.out', 'w') as log:
        job = subprocess.Popen([mpirun, '-np', '4', pw, '-in', 'scf.in'], cwd='B', text=True,
                               stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        for line in job.stdout:
            log.write(line)
            log.flush()
            if keep.search(line):
                print(' '.join(line.split()), flush=True)
    need(job.wait() == 0, 'the calculation stopped. Read B/CRASH and the end of B/scf.out')
    print('\nFinished in %.0f seconds' % (time.monotonic() - start))
    show_log('B')


def test(show=True):
    recovery, magnitude, change, slide = load('analysis.py', ['recovery', 'magnitude', 'change', 'slide'])
    a, d = x.read_log('A')['energy'], x.read_log('D')['energy']
    cases = [('recovery if B were as high as A', lambda: recovery(a, a, d), 0),
             ('recovery if B were as low as D', lambda: recovery(a, d, d), 100),
             ('recovery halfway between them', lambda: recovery(a, (a + d) / 2, d), 50),
             ('length of the vector (3, -4, 12)', lambda: magnitude(3, -4, 12), 13),
             ('change when a force falls from 5 to 3', lambda: change(5, 3), -2),
             ('slide when Zn moves by -2 and O by 1', lambda: slide([-2, -2], [1, 1]), -3)]
    for name, function, expected in cases:
        try:
            result = function()
        except NameError as err:
            raise SystemExit('CHECK: analysis.py: %s' % err)
        if show:
            print('%-40s expected %4d   got %9.4f' % (name, expected, result))
        need(abs(result - expected) < 1e-4, 'correct this function in analysis.py')
    if show:
        print('All six cases passed')


def report():
    test(show=False)
    recovery, magnitude, change, slide = load('analysis.py', ['recovery', 'magnitude', 'change', 'slide'])
    atoms = chosen_atoms()
    outer = set(x.IDS) - atoms
    logs = {k: x.read_log(k) for k in 'ABD'}
    energy = {k: r['energy'] for k, r in logs.items()}
    force = {k: {i: magnitude(*v) for i, v in r['forces'].items()} for k, r in logs.items()}
    diff = {i: change(force['A'][i], force['B'][i]) for i in x.IDS}
    size = {i: abs(v) for i, v in diff.items()}

    full = energy_gap(energy['A'], energy['D'])
    above = energy_gap(energy['B'], energy['D'])
    allowed = full * (100 - RECOVERY_LIMIT) / 100
    percent = recovery(energy['A'], energy['B'], energy['D'])
    peak, peak_ids = largest(force['B'], x.IDS)

    rows = [['case', 'structure', 'E_Ry', 'gain_meV_cell', 'peak_Ry_bohr', 'peak_IDs', 'local_peak', 'local_IDs',
             'outer_peak', 'outer_IDs', 'recovery_pct', 'recovery_margin_pp', 'force_headroom_Ry_bohr',
             'above_D_meV_cell', 'allowed_above_D_meV_cell']]
    for k in 'ABD':
        row = [k, NAMES[k], '%.8f' % energy[k], '%.6f' % ((energy['A'] - energy[k]) * x.RY_TO_MEV)]
        for group in (x.IDS, atoms, outer):
            top, ids = largest(force[k], group)
            row += ['%.8f' % top, ids]
        extra = [percent, percent - RECOVERY_LIMIT, FORCE_LIMIT - peak, above, allowed]
        rows.append(row + (['%.4f' % extra[0], '%.4f' % extra[1], '%.8f' % extra[2],
                            '%.6f' % extra[3], '%.6f' % extra[4]] if k == 'B' else [''] * 5))
    write_table('comparison.csv', rows)

    def rank(values, i):
        return 1 + sum(v > values[i] + SAME for v in values.values())
    rows = [['ID', 'atom', 'group', 'A_force', 'B_force', 'B_minus_A', 'rank_B', 'rank_change',
             'A_Fx', 'A_Fy', 'A_Fz', 'B_Fx', 'B_Fy', 'B_Fz']]
    for i in sorted(x.IDS, key=lambda i: (rank(force['B'], i), i)):
        rows.append([i, x.element(i), 'local' if i in atoms else 'outer']
                    + ['%.8f' % v for v in (force['A'][i], force['B'][i], diff[i])]
                    + [rank(force['B'], i), rank(size, i)]
                    + ['%.8f' % v for k in 'AB' for v in logs[k]['forces'][i]])
    write_table('sites.csv', rows)
    plot(force, atoms, full, full - above, percent, peak, peak_ids)

    summary = [
        'A = starting structure, B = test structure with %d atoms moved, D = reference with all 32 atoms refined' % len(atoms),
        'Energy gain A to D     %.6f meV per cell' % full,
        'Energy gain A to B     %.6f meV per cell' % (full - above),
        'Recovery               %.2f%%   limit at least %.0f%%   margin %+.2f points' % (percent, RECOVERY_LIMIT, percent - RECOVERY_LIMIT),
        'B above D              %.6f meV per cell   limit %.6f' % (above, allowed),
        'Largest force in B     %.8f Ry/bohr on atom %s   limit %.3f   ratio %.2f' % (peak, peak_ids, FORCE_LIMIT, peak / FORCE_LIMIT),
        'Atoms above the limit  %d of 32' % sum(v > FORCE_LIMIT for v in force['B'].values()),
        'Largest change A to B  %.8f Ry/bohr on atom %s' % largest(size, x.IDS),
        'Scope                  refined shifts of %d atoms, fixed cell, one In in 32 atoms, 3x3x2 grid' % len(atoms)]
    if not Path('decision.txt').exists():
        Path('decision.txt').write_text('Decision = CHOICE\nReason = REASON\n\n' + '\n'.join(summary) + '\n')

    show_log('B')
    zn, outer_o = range(1, 16), sorted(outer & set(x.OXYGEN))
    print('\nForces along c (Ry/bohr)      A: down  up     mean        B: down  up     mean')
    for name, ids in [('all 15 Zn', zn), ('O not bonded to In', outer_o)]:
        text = '%-26s' % name
        for k in 'AB':
            f = [logs[k]['forces'][i][2] for i in ids]
            text += '  %7d  %3d  %+.6f' % (sum(v < 0 for v in f), sum(v > 0 for v in f), sum(f) / len(f))
        print(text)
    p, q = x.positions('A'), x.positions('D')
    moves = [[x.shortest(q[i], p[i])[2] for i in ids] for ids in (zn, outer_o)]
    print('From A to D, the zinc atoms slide %+.4f angstrom along c relative to these oxygens' % slide(*moves))
    print('\nSaved comparison.csv, sites.csv, result.png and decision.txt')


def plot(force, atoms, full, gain, percent, peak, peak_ids):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    outer = set(x.IDS) - atoms
    teal, orange, blue, grey, dark = '#00746a', '#b44a1b', '#3969a5', '#61737e', '#163544'
    plt.rcParams.update({'font.size': 11, 'text.color': dark, 'axes.labelcolor': dark,
                         'axes.spines.top': False, 'axes.spines.right': False})
    fig = plt.figure(figsize=(13.6, 7.6))
    grid = fig.add_gridspec(2, 2, left=.075, right=.97, bottom=.15, top=.80, width_ratios=[1, 1.6],
                            wspace=.27, hspace=.55)
    fig.text(.075, .935, 'Moving only indium and its nearest oxygens', size=20, weight='bold')
    fig.text(.075, .885, 'A = starting structure     B = test structure, only these atoms moved     D = reference, all 32 atoms refined', size=12, color=grey)
    fig.text(.075, .035, 'Recovery %.2f%% (limit %.0f%%)     Largest force in B %.5f Ry/bohr on atom %s (limit %.3f)'
             % (percent, RECOVERY_LIMIT, peak, peak_ids, FORCE_LIMIT), size=12, weight='bold')

    ax = fig.add_subplot(grid[0, 0])
    ax.set_title('Energy gain from A', loc='left', weight='bold')
    ax.bar(['B', 'D'], [gain, full], width=.5, color=[teal, blue])
    ax.axhline(full * RECOVERY_LIMIT / 100, ls='--', color=orange)
    ax.text(.5, full * RECOVERY_LIMIT / 100 + .03 * full, '%.0f%% limit' % RECOVERY_LIMIT, color=orange, ha='center')
    ax.text(0, gain + .03 * full, '%.2f' % gain, ha='center', weight='bold')
    ax.text(1, full + .03 * full, '%.2f' % full, ha='center', weight='bold')
    ax.set(ylabel='meV per cell', ylim=(min(0, 1.2 * gain), 1.25 * full))

    ax = fig.add_subplot(grid[1, 0])
    ax.set_title('Largest force in each group', loc='left', weight='bold')
    for shift, ids, colour, label in [(-.18, atoms, teal, 'moved atoms'), (.18, outer, orange, 'other atoms')]:
        ax.bar([n + shift for n in range(3)], [1000 * largest(force[k], ids)[0] for k in 'ABD'],
               width=.34, color=colour, label=label)
    ax.axhline(1000 * FORCE_LIMIT, ls='--', color=dark)
    ax.set_xticks(range(3), list('ABD'))
    ax.set_ylabel('10⁻³ Ry/bohr')
    ax.margins(y=.3)
    ax.legend(frameon=False, ncol=2, loc='upper right', fontsize=10)

    ax = fig.add_subplot(grid[:, 1])
    ax.set_title('Force on every atom', loc='left', weight='bold')
    for i in x.IDS:
        ax.plot([i, i], [1000 * force['A'][i], 1000 * force['B'][i]], color='#b3c0c7', zorder=1)
    ax.scatter(list(x.IDS), [1000 * force['A'][i] for i in x.IDS], s=45, facecolors='white', edgecolors=grey, label='A', zorder=2)
    for ids, colour, label in [(sorted(atoms), teal, 'B, moved atoms'), (sorted(outer), orange, 'B, other atoms')]:
        ax.scatter(ids, [1000 * force['B'][i] for i in ids], s=34, color=colour, label=label, zorder=3)
    for i in (int(n) for n in peak_ids.split('/')):
        ax.scatter([i], [1000 * force['B'][i]], s=130, facecolors='none', edgecolors=dark, zorder=4)
        ax.annotate('%s %d' % (x.element(i), i), (i, 1000 * force['B'][i]), xytext=(0, 12),
                    textcoords='offset points', ha='center', weight='bold')
    ax.axhline(1000 * FORCE_LIMIT, ls='--', color=dark)
    ax.text(.4, 1000 * FORCE_LIMIT + .12, 'limit', color=dark)
    ax.set(xlabel='Atom ID', ylabel='Force (10⁻³ Ry/bohr)', xlim=(0, 33.5), xticks=[1, 5, 10, 15, 20, 25, 30, 32])
    ax.set_ylim(top=1.22 * ax.get_ylim()[1])
    ax.legend(frameon=False, ncol=3, loc='upper right', fontsize=10)
    fig.savefig('result.png', dpi=150)


if __name__ == '__main__':
    commands = {'refs': refs, 'build': build, 'run': run, 'test': test, 'report': report}
    if len(sys.argv) != 2 or sys.argv[1] not in commands:
        raise SystemExit(__doc__)
    need(Path('A/scf.in').exists(), 'open the terminal in the project folder')
    os.environ['OMP_NUM_THREADS'] = '1'
    try:
        commands[sys.argv[1]]()
    except NameError as err:
        raise SystemExit('CHECK: local.py: %s' % err)
