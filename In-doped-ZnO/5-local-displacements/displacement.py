# Structure B = structure A with five atoms moved to their places in D.
from crystal import *

# distance[i] = distance in angstrom from oxygen i to indium 32 in A
def selected(distance):
    cutoff = 2.5
    near = [i for i in distance if distance[i] < cutoff]
    return near + [32]

def build():
    a = positions('A')
    d = aligned(a, positions('D'))
    lines = open('A/scf.in').read().splitlines()
    for i in selected(oxygen_distances(a)):
        shift = shortest(d[i], a[i])
        new = add(a[i], to_fractional(shift))
        lines[19 + i] = '%s %.12f %.12f %.12f' % (element(i), *new)
    write('B/scf.in', lines)
