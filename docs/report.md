# Finite walls and effective mass in CdSe quantum dots

**The infinite-wall model overestimates the absorption energy of small CdSe quantum dots. A finite wall lowers the predicted energy more than an energy-dependent mass does, for the three sets of constants tested. The evidence does not prove that the wall is the cause.**

NR · December 2026 · Draft

## Introduction

A semiconductor crystal a few nanometres wide absorbs light at an energy that depends on its size. The simplest description, the Brus model [1], treats the electron and the hole as particles in a sphere with infinitely high walls. It explains why smaller dots absorb at higher energy, but it overestimates that energy. For a CdSe dot 2.7 nm wide it gives 3.87 eV with the electron mass of Norris and Bawendi [2], against 2.41 eV measured [6].

Two assumptions of the model are questionable: the walls are infinite, and the electron’s effective mass does not change with energy. This project corrects each one separately, then both together, and compares the four resulting models with 14 measured batches of dots.

The finite wall lowers the energy more than the energy-dependent mass, by 0.09 to 0.48 eV for the three sets of constants tested. Which model agrees best with experiment is less certain, because it depends on the wall height and the mass outside the dot. I found no measurement of either for these dots.

Predictions for five of the 14 batches were saved before their table was opened. The main article already gives two of these energies, so three batches count as unseen. Three of the four tests passed. The fourth failed, and the general conclusion it tested was withdrawn.

## Measurements and constants

The measurements come from Tiwari and Fedin [6]. Each batch has an absorption energy and an average diameter from mass spectrometry. Nine batches, 2.7 to 5.1 nm wide, are in the main article. Five more, 2.6 to 5.2 nm wide, are in its supplement.

| Constant | Value | Origin |
| --- | --- | --- |
| Band gap | 1.74 eV | Quoted in [7]. Assumed for the zincblende dots |
| Electron mass | 0.13 or 0.11 | Quoted in [8] and [2] |
| Hole mass | 0.53, varied from 0.45 to 0.63 | Derived from the constants of [2]. No confirmed source for 0.63 |
| Permittivity | 9.7, varied from 6.2 to 9.7 | Quoted in [4] |
| Permittivity outside | 2.0 | Assumed |
| Wall height | 0.6 to 8.9 eV | Model values from [2, 5] |
| Mass outside | 0.13 to 1 | Model values from [2, 5] |

Masses are in units of the free-electron mass. Three complete sets of electron constants are compared: Norris and Bawendi [2], Laheld and Einevoll [5], and my own. In my own set, the wall height of 2.63 eV is an assumption.

## Model and orders of magnitude

The absorption energy is the sum of the band gap, the confinement energies of the electron and the hole, the attraction between them and a polarization term [1]:

```math
E = E_g + E_e + E_h - A + P
```

Four models are compared: the infinite wall (“simple”), the energy-dependent mass (“growing mass”), the finite wall, and both corrections together. The names in quotation marks are those used in the figures and tables. The table below uses the electron constants of Norris and Bawendi, a permittivity of 9.7 inside and 2.0 outside, and a hole mass of 0.53.

| Term for the 2.7 nm dot | Simple model (eV) | Both corrections (eV) |
| --- | --- | --- |
| Band gap E\_g | 1.74 | 1.74 |
| Electron confinement E\_e | 1.88 | 0.73 |
| Hole confinement E\_h | 0.39 | 0.39 |
| Attraction A, subtracted | 0.20 | 0.17 |
| Polarization P | 0.06 | 0.06 |
| Total, against 2.41 measured | 3.87 | 2.75 |

The electron term dominates because the electron is light: 0.11 to 0.13 free-electron masses, against 0.53 for the hole. This is why both corrections act on the electron.

## Derivations

### 1. Infinite wall

For the lowest state, ψ depends only on r. Setting ψ = u/r gives u’’ = −k²u with u(0) = 0, so u = sin(kr). The wall requires u(R) = 0, so kR = π:

```math
E_0 = \frac{\hbar^2\pi^2}{2mR^2}
```

### 2. The rule at a finite wall

When the mass depends on position, the equation is written as

```math
-\frac{\hbar^2}{2}\,\nabla\cdot\left(\frac{1}{m(r)}\nabla\psi\right) + V(r)\,\psi = E\,\psi
```

Integrate it across a shell of thickness 2ε around the wall. V, E and ψ are finite, so their terms vanish as ε → 0. The remaining term gives the rule: **(1/m) dψ/dr is continuous, and so is ψ [2, 3].** With this rule, the probability current is the same on both sides of the wall for any state.

### 3. The energy for a finite wall

Inside, u = sin(kr). Outside, u decays as exp(−qr). Dividing the two conditions removes the unknown amplitudes. With M the mass outside:

```math
x\cot x = 1 - \frac{m}{M}\,(1+qR), \qquad x = kR, \qquad q = \frac{\sqrt{2M(V-E)}}{\hbar}
```

In the limit V → ∞, the right side goes to −∞, so x → π and the infinite wall returns.

![Wave of the electron for an infinite and a finite wall](../figures/wave.png)

*Calculated for a 3 nm dot with my own set: electron mass 0.13, wall 2.63 eV, outside mass 1.*

The wave no longer has to vanish at R, so it curves less and x falls below π. In this example x = 0.60π, and the energy, proportional to x², drops to 36% of its value. The kink at the wall follows from the matching rule: the slope is 7.7 times steeper outside because the mass is 7.7 times larger there.

**Leaking alone does not explain the drop.** How much leaks depends strongly on the constants. For a 3 nm dot:

| Set | Wall (eV) | Outside mass | Electron outside | Confinement energy, infinite → finite wall |
| --- | --- | --- | --- | --- |
| Norris and Bawendi | 8.9 | 1 | 2.5% | 1.52 → 0.73 eV |
| My own | 2.63 | 1 | 6.5% | 1.29 → 0.46 eV |
| Laheld and Einevoll | 0.6 | 0.13 | 46% | 1.29 → 0.51 eV |

A large energy drop can come from a very low wall, or from a heavy outside mass with little leaking.

### 4. Energy-dependent mass

The mass is constant only near the bottom of the band. The model uses m(E) = m(1 + E/E\_g), an approximation. With an infinite wall, E(1 + E/E\_g) = E₀, whose positive solution is

```math
E^* = \frac{E_g}{2}\left(\sqrt{1+\frac{4E_0}{E_g}}-1\right)
```

### 5. Condition for the opposite result

This condition has an exact solution, which explains the shape of figure 1. The two corrections are equal when the finite wall gives the energy E\*. Put E = E\* into the wall equation and solve for V:

```math
x^* = \pi\sqrt{\frac{E^*}{E_0}}, \qquad V_{flip} = E^* + \frac{\hbar^2}{2MR^2}\left[\frac{M}{m}\,(1-x^*\cot x^*)-1\right]^2
```

**Worked example,** 2.7 nm, m = 0.13, M = 1:

1. E₀ = 1.587 eV and E\* = 1.006 eV
2. x\* = 0.796π = 2.50
3. 1 − x\* cot x\* = 4.35, so the bracket is 32.4
4. V\_flip ≈ 23 eV

| Outside mass | Smallest dot, 2.7 nm | Largest dot, 5.1 nm |
| --- | --- | --- |
| 0.13 | 2.82 eV | 4.59 eV |
| 1 | 23.08 eV | 38.93 eV |

The formula agrees with the project’s numerical search to 0.001 eV for all four values. The numbers in this section are checked in [tests/test_report.py](../tests/test_report.py).

**Consequences:**

- For a heavy outside mass, V\_flip is almost proportional to M. Mostly the ratio V/M matters.
- The wall height at which the two corrections are equal increases with the size of the dot. For large R, the wall correction falls as 1/R³ and the mass correction as 1/R⁴, so for any finite wall height, the wall correction is the larger one in a large enough dot.

## Which correction removes more energy

![Figure 1](../figures/figure1_effect.png)

Figure 1 shows, for each outside mass and wall height, which correction lowers the energy more. In the blue area, the finite wall removes at least 0.03 eV more for all nine batches. All three sets of constants give this result. The map is drawn for an electron mass of 0.13. The set of Norris and Bawendi uses 0.11 and was calculated separately.

The blue area ends at 2.2 eV for an outside mass of 0.13, and at 18 eV for an outside mass of 1. Above it, the result depends on the dot or is a tie, in agreement with derivation 5. No measured energy enters this figure, so it compares the sizes of the two effects and not their agreement with experiment.

## Error against size

![Figure 2](../figures/figure2_error.png)

Figure 2 shows the predicted minus the measured energy, with the electron constants of Norris and Bawendi. A positive value means that the prediction is too high. The errors of the smallest and the largest of the nine batches, in eV, are:

| Batch | Simple | Growing mass | Finite wall | Both |
| --- | --- | --- | --- | --- |
| 2.7 nm | +1.46 | +0.72 | +0.46 | +0.34 |
| 5.1 nm | +0.26 | +0.16 | +0.08 | +0.05 |

**Likely reasons the smallest dot is worst here:**

1. Confinement energies are largest there, so an error in the model’s assumptions costs the most.
2. The dot has only about 179 CdSe units. A smooth crystal with bulk constants is a poor description.
3. The energy is most sensitive to size there: 0.06 eV for 0.1 nm at 2.7 nm, against 0.012 eV at 5.1 nm.

The size alone is unlikely to explain it. The reported ±0.2 nm is worth about 0.12 eV, and the best model misses by 0.34 eV.

**Limit.** This pattern is not universal. With my own set and a permittivity of 6.2, the models with a finite wall miss most at 5.0 nm, where they are about 0.11 to 0.12 eV too low.

## Trend with size

![Figure 3](../figures/figure3_trend.png)

The energy above the gap is fitted by a power law, E − E\_g ∝ 1/Dⁿ. On logarithmic axes, n is the slope. Halving D multiplies the energy above the gap by 2ⁿ. Figure 3 compares the measured and calculated values of n.

| Data or model | n |
| --- | --- |
| Infinite wall, confinement only | 2 |
| Four models, all combinations | 1.62 to 2.22 |
| First nine batches | 1.22 |
| Three unseen batches | 1.85 |
| All 14 batches | 1.37 |

**Why models differ from 2.** The attraction falls only as 1/R, so it cancels a larger share in big dots and makes the simple model steeper. Both corrections lower small dots most, which makes the curve flatter.

**Result of the blind test.** For the first nine batches, no model reproduces the measured trend. The prediction saved before opening the new table was that this would happen again. It did not, so the mismatch cannot be called a general failure of the models.

**Limits.** Three points give a rough slope: a size error of 0.1 nm moves it between about 1.5 and 2.3. The value also depends on the gap subtracted. For the first nine batches, n goes from 1.03 with a gap of 1.66 eV to 1.28 with 1.76 eV. The method used to measure the size matters too. Eight of the nine batches also have a diameter from electron microscopy. With these diameters n is 1.49, and a small share of the combinations agrees with it: 8% for the finite wall and 6% for both corrections.

## Why a larger correction need not fit better

The final error is the initial error minus the correction. A good correction has the right size at every diameter. A correction that is too large changes the sign of the error.

| My own set, permittivity 6.2 | Average signed error (eV) | Average absolute error (eV) |
| --- | --- | --- |
| Simple | +0.42 | 0.42 |
| Growing mass | +0.18 | 0.18 |
| Finite wall | −0.05 | 0.06 |
| Both | −0.07 | 0.07 |

Both corrections together remove the most energy, but they overshoot. The finite wall alone is slightly closer, although the difference is below 0.03 eV and counts as a tie. With a permittivity of 9.7, the order of the last two reverses.

Agreement can also come from two errors that cancel, for example a wall that is too low and a gap that is too large. This is why the project separates “larger effect” from “better agreement”.

## What the evidence supports

| Claim | Status |
| --- | --- |
| The simple model is too high | Holds for all 14 batches |
| The finite wall removes more energy | Holds for all three sets, by at least 0.09 eV. Not for every possible wall |
| The finite wall fits better than the growing mass | 78% of 4,914 combinations, but 51% when three other assumptions change together, and 49% if all dots are 0.39 nm larger than reported |
| Both corrections together fit best | Not robust: 56%, or 41% with a gap of 1.66 eV for zincblende |
| No model follows the trend | Withdrawn as a general claim |
| The finite wall is the true cause | Not shown |

The 4,914 combinations vary the wall height, outside mass, hole mass and permittivity. A model counts as better only if its average error is at least 0.03 eV smaller. The 0.39 nm shift is the average difference between the two size methods. Percentages count combinations. They are not probabilities.

## Discussion

**Dependence on the constants.** The main result holds below a known boundary, shown in figure 1. All three sets lie below it, but I found no measurement of the wall height or the outside mass for these dots. The wall height was scanned and not fitted, because one adjustable number can absorb errors in the gap, the hole or the sizes.

**Treatment of the hole.** The hole has an infinite wall and a mass of 0.53. This value comes from a model that mixes the heavy-hole and light-hole bands, where the simple particle with the same lowest energy has a mass of 0.526. It reproduces the energy, not the shape of the wave. The hole is the same in all four models, so it cancels in figure 1 but affects figure 2.

**Validity of effective-mass theory.** The theory assumes a wave that varies slowly over many unit cells. This is doubtful for a dot of about 179 CdSe units. All four models share this error, so comparing them cannot reveal it.

**Checks of the calculation.** The code reproduces a table of Chhabra et al. [3], a curve of Norris and Bawendi [2] within 0.006 eV, and a table of Brus [1] within 0.01 eV. A separate implementation repeated the main results. These checks validate the calculation, not the physics.

**Relation to earlier work.** Norris and Bawendi already combined both corrections in 1996. The contribution here is a test of how robust the conclusions are, with a blind check on data from 2026.

## Conclusion

The infinite-wall model is too high for all 14 batches. For the three sets of constants tested, a finite wall lowers the predicted energy more than an energy-dependent mass does, and the analytical condition for the opposite result is known. The data do not decide which model is best, and they do not show that the finite wall is the true cause. Independent values for the wall height and the outside mass would be the most useful next step, followed by more dots below 3 nm.

## Tools

The calculations use Python with NumPy, SciPy and pandas. I used AI tools for help with the code and the writing.

## References

1. L. E. Brus, J. Chem. Phys. 80, 4403 (1984). [doi:10.1063/1.447218](https://doi.org/10.1063/1.447218)
2. D. J. Norris and M. G. Bawendi, Phys. Rev. B 53, 16338 (1996). [Text](https://fizyka.umk.pl/~wj/EDU/Pracownia_Projektowa/CdSe_QD_spectra.pdf)
3. M. S. Chhabra, V. Ranjan and V. A. Singh (1999). [arXiv:cond-mat/9902310](https://arxiv.org/abs/cond-mat/9902310)
4. L.-W. Wang and A. Zunger, Phys. Rev. B 53, 9579 (1996). [Text](https://www.colorado.edu/faculty/zunger-matter-by-design/sites/default/files/attached-files/282.pdf)
5. U. Laheld and G. Einevoll, Phys. Rev. B 55, 5184 (1997). [Abstract](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.55.5184). Constants still to be checked in the original
6. N. Tiwari and I. Fedin, Nanomaterials 16, 895 (2026), Tables 1, 2 and S2. [Text](https://pmc.ncbi.nlm.nih.gov/articles/PMC13415139/)
7. [arXiv:cond-mat/0409221](https://arxiv.org/abs/cond-mat/0409221), quoted for the band gap
8. Lin et al., J. Phys. Chem. C (2015), p. 7495, quoting Wheeler and Dimmock (1962). [Text](https://chemistry.ucmerced.edu/sites/chemistry.ucmerced.edu/files/page/documents/lin_2015.pdf)
