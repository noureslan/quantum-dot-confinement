# How robust the conclusions are

Run `python -m qdot.breaks` (about 20 seconds) and `python -m qdot.blind`. Tables are in `results/m5_*.csv` and `results/blind_*.csv`.

## What was changed

| Change | Label | Source |
| --- | --- | --- |
| Fuller mass rule, Eq. 3 of Norris and Bawendi (1996), p. 16342, with Ep = 17.5 eV and a spin-orbit splitting of 0.42 eV | R | The mass at the bottom of the band stays 0.13 or 0.11 |
| Soft hole wall, with the same height and outside mass as the electron | I | My assumption. Tried for the models with a finite wall, and for every model |
| Band gap of 1.66 eV for the five zincblende dots | I | A reviewer's recollection, a what-if value |
| The first, the second (models with a finite wall) and the third together | I | |

Each change runs over the same 4,914 combinations as [the main comparison](comparison.md), with full electrostatics. "Most" means more than half.

## Result

| Conclusion of the main comparison | Reference | Fuller rule | Soft hole, finite-wall models / every model | Gap 1.66 | All together | Blind test | Verdict |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1. The wall removes more energy in all three sets | At least 0.091 eV | 0.092 | 0.091 / 0.091 | 0.091 | 0.092 | Not tested | **Survives** |
| 2. The simple model is always too high, on average by at least | 0.39 eV | 0.39 | 0.39 / 0.35 | 0.34 | 0.34 | Pass | **Survives** |
| 3. A single correction is never clearly best (share where it is) | 0.08% | 0.4% | 0.8% / 2.7% | 2.6% | 11% | Pass, for the three sets | **Fails** as "never", holds as "rarely" |
| 4. Both corrections are clearly best in most combinations | 56% | 57% | 51% / 51% | 41% | 35% | Nothing clearly beats them | **Fails** |
| 5. The wall fits better than the growing mass in most combinations | 78% | 69% | 79% / 72% | 70% | 51% | Pass | **Survives**, only just when all changes are combined |
| 6. No model follows the trend (largest share that passes) | 0% | 0% | 0.2% / 0.2% | 0% | 11% | Fail | **Fails** |

In conclusion 1 the soft hole cancels, because all models get the same hole when the electron corrections are compared. That part of the test cannot fail.

## Blind test

The rules and predictions were saved at 14:43:43 UTC on 25 December 2026, before the table was opened. The checksums are in `results/blind_predictions.sha256`, and a test compares them. The saved file still uses `version2`, the earlier name of my own set, because it must stay exactly as it was.

The data are in Table S2, p. S10 of the supplement of Tiwari and Fedin (2026). [R] They were taken from the public PubMed Central archive.

| Dot | Energy (eV) | Diameter (nm) | Unseen |
| --- | --- | --- | --- |
| 1 | 2.47 | 2.6 ± 0.4 | Energy known |
| 2 | 2.29 | 3.5 ± 0.4 | Yes |
| 3 | 2.17 | 4.1 ± 0.4 | Yes |
| 4 | 2.07 | 4.6 ± 0.5 | Yes |
| 5 | 1.99 | 5.2 ± 0.5 | Energy known |

| Test on the three unseen dots | Norris and Bawendi | Laheld and Einevoll | My own set | Answer |
| --- | --- | --- | --- | --- |
| B1. Simple model too high, smallest error | +0.37 eV | +0.27 eV | +0.27 eV | Pass |
| B2. Wall better than growing mass, by | 0.13 eV | 0.15 eV | 0.18 eV | Pass |
| B3. Average error of both corrections minus the best other model | −0.06 eV | −0.03 eV | +0.02 eV | Pass |
| B4. Smallest model power minus measured power, must exceed 0.2 | −0.16 | −0.18 | −0.15 | **Fail** |

**B4 failed, although a pass was expected.** The measured power of the three unseen dots is 1.85. That is close to the models, and far from the 1.22 of the first nine dots.

Three dots over a narrow range give a rough power. A random size error of 0.1 nm moves it between about 1.5 and 2.3. All five dots of the table give 1.53, and all 14 dots together give 1.37 [C, worked out after opening the table]. So the trend mismatch is real for the first nine dots, but the new dots do not confirm it. It cannot be called a general failure of the models.

## What cannot be tested here

- Which wall height and outside mass are right. I found no source that measures them for these dots.
- Whether leaking is the true cause of the failure of the simple model.
- Errors that all four models share, such as treating the crystal as smooth.
