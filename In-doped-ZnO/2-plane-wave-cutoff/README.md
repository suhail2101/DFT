# 2. Plane-wave cutoff

[Watch the recording](https://youtu.be/kB73rCYG4Ok)

**Question:** is the 50 Ry cutoff recommended by SSSP enough, or is 80 Ry needed?

**Answer:** 50 Ry, with a density cutoff of 400 Ry.

![Pressure and energy against the plane-wave cutoff](cutoff_convergence.png)

*4-atom ZnO cell, density cutoff always 8 times larger. The 30 Ry point (-685 kbar) is left out of the plot.*

- The total energy keeps falling and seems to ask for 80 Ry. At 50 Ry it is still 21 meV per atom higher.
- Pressures and energy differences decide the later work, and there most of that error cancels. From 50 to 80 Ry the pressure varies by 3.28 kbar, a lattice error under 0.1%.
- Direct test: squeezing the cell by 2% in volume costs 10.39 meV per atom at 50 Ry and 10.31 at 80 Ry. The difference is 0.07, against a limit of 1.

| File | Content |
|---|---|
| `zno.scf.in`, `zno.scf.out` | Reference run at 50 Ry: -1006.56877794 Ry, 47.99 kbar |
| `ecut_table.txt` | Energy and pressure at seven cutoffs, and the squeeze energies |
| `v98_50.in` | Input of the squeezed cell |

The starting input was prepared with help from AI tools. The cutoff was not tested for indium, where it relies on the SSSP test.
