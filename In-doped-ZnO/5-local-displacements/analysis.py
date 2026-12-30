# Compare B with both limits: recovery at least 90 percent, every force at most 0.001 Ry/bohr.
from math import sqrt
from statistics import mean
from crystal import read_log

# a, b, d = energies of A, B and D
def recovery(a, b, d):
    return 100*(a-b)/(a-d)

# x, y, z = the three components of the force on one atom
def magnitude(x, y, z):
    return sqrt(x*x + y*y + z*z)

# old = force size on an atom in A,  new = force size on the same atom in B
def change(old, new):
    return new - old

# zinc, oxygen = movements along c from A to D, one number per atom in angstrom
def slide(zinc, oxygen):
    return mean(zinc) - mean(oxygen)

if __name__ == '__main__':
    A, B, D = read_log('A'), read_log('B'), read_log('D')
    a, b, d = A['energy'], B['energy'], D['energy']
    gain = recovery(a, b, d)
    print('Recovery', gain, 'pass:', gain >= 90)
    for log in A, B, D:
        size = [magnitude(*f) for f in log['forces'].values()]
        top = max(size)
        over = sum(f > 0.001 for f in size)
        print('Peak', top, 'atom', size.index(top) + 1, 'over limit', over)
