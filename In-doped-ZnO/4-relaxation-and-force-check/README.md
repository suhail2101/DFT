# 4. Relaxation and force check

[Watch the recording](https://youtu.be/wghkDSkw2Ag)

**Question:** does a structure relaxed at the Gamma point still pass the force limit on the finer 3x3x2 grid?

**Answer:** no. The largest force is 0.01115 Ry/bohr, about 11 times the limit of 0.001, and 30 of 32 atoms are above it.

- The cell has 409 electrons. An odd number cannot fill bands in pairs, so the runs use Marzari-Vanderbilt smearing.
- The relaxation converged after 18 self-consistent cycles. The In-O bonds grew from about 2.00 to 2.09 angstrom.
- The relaxed positions were then checked once on the 3x3x2 grid. The largest force is on oxygens 25, 27 and 29, three of the four bonded to indium.
- Decision: refine the structure further before using it for electronic properties.

| File | Content |
|---|---|
| `relax.in`, `relax.out` | Relaxation at the Gamma point |
| `check.in`, `check.out` | Force check on the 3x3x2 grid, -7735.78493326 Ry |
| `f.awk`, `forces.txt` | Program that calculates the full force on each atom, and its ranked result |

The draft input and the first version of `f.awk` were prepared before the study as starter files. AI tools helped with the preparation.
