# 5. Local displacements and residual forces

[Watch the recording](https://youtu.be/ENXIrGmkrEg)

**Question:** is it enough to move only indium and its four nearest oxygens, or must all 32 atoms be refined?

**Answer:** all 32 atoms must be refined.

![Energy gain and forces of structures A, B and D](result.png)

| Structure | Atoms moved | Energy gain (meV per cell) | Largest force (Ry/bohr) |
|---|---|---|---|
| A, starting structure from study 4 | none | 0 | 0.01115 |
| B, test structure | indium and 4 oxygens | 8.74 | 0.01008 |
| D, reference | all 32 | 35.01 | 0.00047 |

Two limits were set before the test: at least 90% of the energy gain, and at most 0.001 Ry/bohr on every atom. B fails both. It recovers 24.97%, and 30 of its 32 atoms are above the force limit.

**Why B fails.** From A to D, the zinc and oxygen layers slide by about 0.019 angstrom against each other along c. Moving five atoms cannot do this.

| File | Content |
|---|---|
| `A/`, `B/`, `D/`, `refinement/` | Quantum ESPRESSO inputs and logs |
| `displacement.py` | Selects the atoms and builds B |
| `analysis.py` | Compares A, B and D with the limits |
| `crystal.py`, `local.py` | Helpers: periodic distances, log checks, tables and plot |
| `shifts.csv`, `sites.csv`, `comparison.csv` | Atom shifts, forces per atom, summary |
| `decision.txt` | The decision and its reasons |

`python3 analysis.py` prints the comparison and `python3 local.py report` remakes the tables and the plot.

B was run with copies of the pseudopotentials in which only the header text was edited. The data are unchanged, but the MD5 codes in its log differ from those of A and D. `crystal.py` lists both sets.

`crystal.py`, `local.py` and the templates of the two short scripts were written with AI tools. The lines completed by hand were also drafted with them.
