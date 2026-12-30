import re
from math import pi, sqrt

# 1. The cell of the indium crystal, in angstrom
A, C = 6.576396956, 10.535107010
volume = sqrt(3)/2*A*A*C

# 2. Wave vector of the electrons that carry the current (one electron per cell)
kF = (3*pi**2/volume)**(1/3)
unit = 2*pi/A
edge = pi/C/unit
print('kF', round(kF/unit, 4), ' zone edge along c', round(edge, 4),
      ' folded points', round(2*edge - 0.42, 4), round(2*edge - 0.46, 4))


# 3. Two ways to get the mass from the levels
def bottom(e):
    return 3.81*(0.05*unit)**2/(e[1] - e[0])


def slope(e1, e2):
    return 7.62*kF*0.04*unit/abs(e2 - e1)


# 4. Read one band at the last six k-points of a log
def levels(log, across, along):
    blocks = open(log).read().split('bands (ev):')[-6:]
    bands = [across]*4 + [along]*2
    return [float(re.findall(r'-?\d+\.\d{4}', b)[n - 1]) for b, n in zip(blocks, bands)]


# 5. Print the levels and the masses of one crystal, and keep the masses for the chart
results = {}


def show(log, across, along):
    e = levels(log, across, along)
    m = [round(x, 3) for x in (bottom(e), slope(e[2], e[3]), slope(e[4], e[5]))]
    print(log, 'levels', *e)
    print(log, 'mass: bottom', m[0], ' across c', m[1], ' along c', m[2])
    results[log] = m
    return slope(e[2], e[3])


# 6. Wavelength where the crystal starts to reflect, in nanometres
def light(m):
    print('reflects beyond', round(33.39*sqrt(volume*m*3.74)),
          ' with the common mass 0.28:', round(33.39*sqrt(volume*0.28*3.74)))


# 7. Draw the masses of all crystals as a bar chart
def plot():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    names = {'pure.out': 'Pure ZnO', 'extra.out': 'Extra electrons, no indium', 'indium.out': '6.25% indium'}
    bars = [('Bottom of the band', '#257de0'), ('At kF, across c', '#f47230'), ('At kF, along c', '#00b894')]
    fig, ax = plt.subplots(figsize=(9, 5))
    for i, (label, color) in enumerate(bars):
        places = [n + 0.27*(i - 1) for n in range(len(results))]
        b = ax.bar(places, [m[i] for m in results.values()], 0.25, color=color, label=label)
        ax.bar_label(b, fmt='%.3f', padding=3, fontsize=12)
    ax.set_xticks(range(len(results)), [names[log] for log in results], fontsize=12)
    ax.set_ylabel('Electron mass (free electron = 1)', fontsize=12)
    ax.set_ylim(0, 0.85)
    ax.spines[['top', 'right']].set_visible(False)
    ax.legend(loc='upper center', ncol=3, frameon=False, fontsize=12)
    fig.tight_layout()
    fig.savefig('masses.png', dpi=150)


# 8. The bands I choose for each crystal
show('pure.out', 27,27)
show('extra.out', 27,27)
mass = show('indium.out', 205, 206)
light(mass)
plot()