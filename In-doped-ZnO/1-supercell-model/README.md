# 1. Supercell model

[Watch the recording](https://youtu.be/jgUCD4Hz5os)

**Question:** which supercell represents dilute indium doping at a cost DFT can afford?

| Cell | Atoms | Indium | Verdict |
|---|---|---|---|
| 2x2x1 | 16 | 12.5% | Too much doping, and indium images only about 5.2 angstrom apart along c |
| **2x2x2** | **32** | **6.25%** | **Chosen** |
| 3x3x2 | 72 | 2.8% | About 11 times the cost of the 32-atom cell |

![Zn15InO16 supercell, indium in pink](InZnO_222_ball_and_stick.png)

*Zn15InO16. Zinc is grey, oxygen red, indium pink. Indium appears twice because VESTA also draws the atom's copy at the cell edge.*

**Method.** The measured ZnO crystal was opened in VESTA and its symmetry removed first. Otherwise VESTA would replace every equivalent zinc atom at once. One zinc in the 2x2x2 cell was then replaced by indium. The cell keeps the measured lattice (a = 6.4988, c = 10.4108 angstrom) and is not relaxed here.

| File | Content |
|---|---|
| `ZnO_COD_2300112.cif` | Starting crystal, Crystallography Open Database |
| `InZnO_222.cif`, `InZnO_222.vasp` | Finished supercell in two formats |
| `ZnO_222.vesta`, `ZnO_222_polyhedra.png` | The 32-atom cell before the substitution |
