# Indium-doped ZnO from first principles

How do you build a reliable computer model of zinc oxide with 6.25% indium, and what does the indium do to the electrons that carry the current? These six studies answer that in order. Each one starts from the result of the one before.

Method: DFT with the PBE functional in Quantum ESPRESSO 7.5. Structures were built and viewed in VESTA, and the analysis is in Python and AWK.

| Study | Question | Result | Recording |
|---|---|---|---|
| [1. Supercell model](1-supercell-model) | Which supercell represents dilute doping at a cost DFT can afford? | 2x2x2 cell, 32 atoms, Zn15InO16, 6.25% In | [Watch](https://youtu.be/jgUCD4Hz5os) |
| [2. Plane-wave cutoff](2-plane-wave-cutoff) | Is 50 Ry enough, or is 80 Ry needed? | 50 Ry. A 2% squeeze costs the same energy within 0.07 meV per atom | [Watch](https://youtu.be/kB73rCYG4Ok) |
| [3. Density cutoff and k-points](3-density-cutoff-and-k-points) | Which density cutoff and k-point grid? | 400 Ry and 6x6x4, which is 3x3x2 on the 32-atom cell | [Watch](https://youtu.be/coqqL1UXVNg) |
| [4. Relaxation and force check](4-relaxation-and-force-check) | Does a structure relaxed at the Gamma point hold on a finer grid? | No. The largest force is about 11 times the limit | [Watch](https://youtu.be/wghkDSkw2Ag) |
| [5. Local displacements](5-local-displacements) | Is it enough to move only indium and its four oxygens? | No. That recovers 25% of the energy gain, so all 32 atoms must be refined | [Watch](https://youtu.be/ENXIrGmkrEg) |
| [6. Electron mass](6-electron-mass) | What makes the electrons heavier? | First band filling, then the indium atoms. The extra electrons alone change almost nothing | To follow |

![Electron mass in pure ZnO, ZnO with extra electrons, and 6.25% In-doped ZnO](6-electron-mass/masses.png)

*Electron mass from study 6. At the Fermi level it rises from 0.613 to 0.687 across the c axis with 6.25% indium.*

## Running the calculations

1. Install Quantum ESPRESSO 7.5 and Python 3 with Matplotlib.
2. Download the three pseudopotentials listed in [pseudo](pseudo/README.md). They are not stored here.
3. Put them in a folder called `pseudo` inside the study folder you want to run.
4. Run an input, for example `mpirun -np 4 pw.x -in zno.scf.in > zno.scf.out`.

The 4-atom cells take seconds to about two minutes. The 32-atom cells took about 8 to 27 minutes on a laptop with 4 processes, and the full refinement in study 5 took 1 h 43 min.

## Limits

- One ordered indium position at 6.25%, so no disorder and no other concentrations.
- PBE gives a band gap that is too small (0.80 eV here for ZnO, measured 3.4 eV). This also affects the electron masses.
- The cell size is fixed in studies 4 to 6. Only the atoms move.

## Use of AI

AI tools helped with this work. Several input files, the helper scripts in study 5 and the analysis program in study 6 were prepared with them, and so were the drafts of the code lines completed by hand in study 5. The calculations were run and the results interpreted by Suhail Ahmad Khan. Each study says which files this concerns.

## Sources

- ZnO crystal structure: Crystallography Open Database entry [2300112](https://www.crystallography.net/cod/2300112.html), Sowa and Ahsbahs, J. Appl. Cryst. (2006).
- Pseudopotentials: SSSP 1.3.0 PBE efficiency library, [doi.org/10.24435/materialscloud:f3-ym](https://doi.org/10.24435/materialscloud:f3-ym).

Units: 1 Ry = 13.606 eV, 1 bohr = 0.529 angstrom, 1 kbar = 0.1 GPa.
