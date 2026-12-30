# 3. Density cutoff and k-points

[Watch the recording](https://youtu.be/coqqL1UXVNg)

**Question:** is the 400 Ry density cutoff needed, and which k-point grid is accurate enough and also fits the 32-atom cell?

**Answer:** keep 400 Ry, and use 6x6x4. The limits are 1 meV per atom and 3.85 kbar.

- **Density cutoff:** all values from 200 to 600 Ry pass both limits. 400 Ry stays because lowering it saves little time.
- **4x4x2 grid:** 7.1 meV per atom from the finest grid (10x10x8), so it fails. Its pressure is only 0.35 kbar off, so a pressure test alone would have passed it.
- **6x6x4 grid:** 0.55 meV per atom and 0.05 kbar from the finest grid, so it passes. The 32-atom cell is twice as long in each direction, so it needs exactly half: 3x3x2.

| File | Content |
|---|---|
| `dual_table.txt` | Energy, pressure and run time at five density cutoffs |
| `kpts_table.txt` | Number of k-points, energy and pressure for four grids |
| `k10.out` | Log of the finest grid |

The input is `zno.scf.in` from [study 2](../2-plane-wave-cutoff), with `ecutrho` or the grid changed. The tests used pure ZnO. The doped cell behaves like a metal and can need a finer grid.
