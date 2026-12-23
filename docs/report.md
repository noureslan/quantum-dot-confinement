# Why does the particle-in-a-box model fail for small quantum dots?

## Question

A smaller quantum dot absorbs bluer light because its electron and hole are confined more tightly. The Brus model describes this with infinitely high walls and constant effective masses, but it predicts energies that are too high for small dots. This report asks how much of that error comes from the walls and how much from the electron mass. A model is called accurate when it is within 0.1 eV of experiment, a tolerance fixed before the comparison.

## Method

The first absorption energy of a dot of radius $R$ is

$$E = E_g + E_e + E_h - 1.786\,\frac{e^2}{4\pi\varepsilon_0\varepsilon R}$$

where $E_g$ is the bulk band gap, $E_e$ and $E_h$ are the electron and hole confinement energies, and the last term is their attraction. Four models use this formula and differ only in $E_e$ and $E_h$:

| | Constant mass | Varying electron mass |
| --- | --- | --- |
| **Infinite walls** | 1. Brus | 2. Mass only |
| **Finite walls** | 3. Walls only | 4. Both |

**Walls.** Outside the dot the particle has the free-electron mass, and both $\psi$ and $\frac{1}{m}\frac{d\psi}{dr}$ are continuous at the wall. The wall height is half the difference between the band gaps of the surrounding medium and the dot. The central value uses a 7 eV medium, giving 2.63 eV for CdSe, and 5 and 9 eV give the range.

**Mass.** The electron mass grows with its confinement energy, $m(E) = m_e(1 + E/E_g)$, the simplest two-band form. The hole mass stays constant.

**Solver.** The radial equation is written as a matrix, and its smallest eigenvalue is the ground-state energy. The solver agrees with the exact infinite-well formula and with the finite-well matching condition to within 0.1%.

**Experiment.** The models are compared with two published CdSe sizing curves and nine measured samples of dots, whose sizes come from mass spectrometry and NMR. Eight of them also have a TEM size, used as a second check. The curves differ from each other by at most 0.04 eV between 2 and 8 nm.

## Results

![Error against diameter](../figures/error_vs_diameter.png)

**The Brus model** is within 0.1 eV of the Yu curve only from 5.9 nm. At 3 nm it is about 1 eV too high.

**Finite walls** remove 0.93 eV at 3 nm, and the varying mass alone removes 0.43 eV. Together they remove 0.96 eV, much less than the sum. Finite walls already lower the electron's energy, which leaves little for the varying mass to correct.

![Size of each effect](../figures/effect_sizes.png)

**With the central wall height,** model 3 stays within 0.1 eV from 2 to 8 nm, and its mean error on the measured dots is 0.08 eV. Over the full range of wall heights, the error reaches about 0.20 eV near 2 nm.

**The way the dots are measured matters.** The TEM sizes are 0.2 to 0.8 nm smaller than the mass-spectrometry sizes for the same samples. With the TEM sizes, the mean error of model 3 falls to 0.03 eV and that of the Brus model rises to 0.58 eV. The ranking of the four models is the same with both.

**The mass outside the dot matters even more.** Changing it from 1 to 0.5 raises the error at 2 nm from 0.01 to 0.31 eV.

![Effect of the outside mass](../figures/outside_mass.png)

**The hole mass can change the ranking.** The value 0.45 comes from measurements on bulk CdSe, but a semiconductor handbook lists heavy-hole masses from 0.9 to 2.14 depending on direction. With 0.9, the mean error on the measured dots is 0.16 eV for model 3 and 0.13 eV for model 2, so the finite walls no longer do better than the varying mass.

**CdTe** was predicted with the same choices and its own constants. Model 3 is within 0.1 eV from 3.9 nm but 0.23 eV too low at 3 nm.

![CdTe test](../figures/cdte_test.png)

## Conclusion

With the commonly used CdSe masses, finite walls can explain most of the Brus model's error and matter more than the varying mass. This does not show that they are the true cause. The agreement relies on a wall height and an outside mass that are not known independently, a heavier hole reverses the ranking on the measured dots, and the same choices are less accurate for small CdTe dots.

## Limits

- The dot is a perfect sphere with one electron band and one hole band. Real valence bands mix, and surfaces are ignored.
- The mass-spectrometry sizes assume the density of bulk CdSe.
- Bulk constants are used for dots only a few atoms across.
- The attraction term assumes infinite walls in all four models, so it is not fully consistent with models 3 and 4.
- TEM diameters are accurate to about one lattice plane. A 0.35 nm size error changes the energy of a 3 nm dot by 0.06 to 0.09 eV, close to the tolerance.
- The sizing curves are fits, and only nine measured dots are used, none smaller than 2.7 nm.

## Next steps

1. Calculate the attraction from the finite-wall wave functions.
2. Find independent values for the wall height and the outside mass, and treat the hole with a multi-band model.
3. Add more measured dots below 3 nm, where the models differ most.

Sources are listed in [data/SOURCES.md](../data/SOURCES.md).
