# 6. Electron mass at the Fermi level

**Question:** what changes the electron mass in indium-doped ZnO: band filling, the extra electrons, or the indium atoms?

**Answer:** first band filling, then the indium atoms. The extra electrons alone change almost nothing.

![Electron masses in the three crystals](masses.png)

- **Band filling:** at the bottom of the band the mass is 0.145 in pure ZnO. At the wave vector of the current-carrying electrons (kF) it is 0.613 across c and 0.629 along c.
- **Extra electrons:** adding the electrons without indium leaves those values at 0.613 and 0.630.
- **Indium atoms:** with 6.25% indium they rise to 0.687 and 0.690.
- **Consequence:** the crystal should start to reflect beyond about 1063 nm, so visible light can pass. The commonly assumed mass of 0.28 would give 679 nm.

**A trap.** Along c, the 32-atom cell folds the bands. Band 205 gives a believable but wrong mass of 0.738. The folded band 206 is the right one.

| File | Content |
|---|---|
| `pure.in`, `pure.out` | Pure ZnO, 4 atoms |
| `extra.in`, `extra.out` | ZnO with extra electrons and no indium |
| `indium.in`, `indium.out` | Refined 32-atom crystal with 6.25% indium |
| `mass.py` | Reads the three logs, calculates the masses and draws the chart |
| `result.txt` | Printed result and conclusion |

`python3 mass.py` repeats the analysis from the three logs. The inputs and the first version of `mass.py` were prepared with AI tools. A change is counted only above 0.02 electron masses.
