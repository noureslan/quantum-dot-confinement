# Why does the particle-in-a-box model fail for small quantum dots?

A quantum dot is a crystal a few nanometres wide. The smaller it is, the more energy it needs to absorb light. The simplest model treats the electron and the hole it leaves behind as particles in a round box with infinitely high walls. For small cadmium selenide (CdSe) dots, this model predicts too much energy.

This project tests two corrections, for the electron only, against 14 measured batches of dots:

- **Finite wall:** the electron can leak a little out of the dot.
- **Growing mass:** the electron gets heavier as its energy rises.

All 14 measurements come from [Tiwari and Fedin (2026)](https://pmc.ncbi.nlm.nih.gov/articles/PMC13415139/): nine from the main text and five from the supplement. The constants and their sources are in [data/constants.csv](data/constants.csv), and the references are in [docs/sources.md](docs/sources.md).

![Error of each model against dot size](figures/figure2_error.png)

*Nine batches measured by Tiwari and Fedin (2026), with the constants of Norris and Bawendi (1996). Zero means that the model agrees with the measurement.*

## Demo

```bash
pip install -r requirements.txt
python -m qdot
```

This compares the four models with nine measured batches. Part of the output:

```text
Average error / average signed error (eV)

permittivity_static, full electrostatics
  simple  0.492 / +0.492
  mass    0.257 / +0.257
  wall    0.038 / +0.014
  both    0.036 / -0.009
```

The simple model is wrong by about half an electronvolt, always too high. With a finite wall, the error falls to about 0.04 eV. This is one set of constants. Other sets give other numbers, so the results below use many.

## Results

| Question | Answer |
| --- | --- |
| Is the simple model too high? | Yes, for all 14 batches |
| Which correction removes more energy? | The finite wall, for all three sets of constants tested |
| Which single correction fits better? | The finite wall, in 78% of 4,914 combinations of constants. This falls to 51% when all the assumptions change at once, and to 49% if every dot is really 0.39 nm larger |
| Is using both corrections always best? | No. It is clearly best in 56% of the combinations, and in 41% with another band gap for some of the dots |
| Do the models follow the change with size? | Not settled. The first nine batches say no, and three new ones say yes |

The percentages count combinations of constants. They are not probabilities.

![Which correction removes more energy, for each wall height and outside mass](figures/figure1_effect.png)

![How steeply the energy falls with size, measured and in the models](figures/figure3_trend.png)

**Read more in the [report](docs/report.md)**, with the derivations, the discussion of each figure and the references.

## Limits

- **The true cause is still open.** A model that fits better does not prove why the simple one fails.
- **The wall height is uncertain.** I found no measurement for these dots. A high wall together with a light mass outside can reverse the first result.
- **The trend with size is uncertain.** The three new batches give only a rough answer.
- **All four models treat the crystal as smooth.** This is a likely problem for very small dots.

## How it was tested

- The code repeats three published results, from Brus (1984), Norris and Bawendi (1996) and Chhabra et al. (1999): [published.md](docs/published.md).
- A separate implementation gives the same main tables.
- The predictions for the last five batches were saved before the table of measurements was opened. Three of the five count as unseen, because the main paper already gives the other two energies. One of four expectations failed, and it is reported: [breaks.md](docs/breaks.md).
- 238 automatic tests check the code. Known mistakes were planted on purpose to see whether the tests notice them.

## Run everything

Tested with Python 3.13 and 3.14.

```bash
pip install -r requirements.txt
python -m pytest                  # all tests, a few minutes
python -m qdot                    # the demo above
python -m qdot.compare            # the main comparison, writes results/
python -m qdot.breaks             # tries to break the conclusions
python -m qdot.blind              # the blind test
python figures/make_figures.py    # draws the figures
python tests/errors/plant.py tests/errors/known.csv   # plants known mistakes
```

`plant.py` also takes the other lists in `tests/errors/`.

## What is in this project

| Path | Contents |
| --- | --- |
| [docs/report.md](docs/report.md) | The report, with the derivations and the figures |
| [docs/sources.md](docs/sources.md) | Every paper used, and how it was read |
| [docs/model.md](docs/model.md) | The equations, with a source for every line |
| [docs/hole.md](docs/hole.md) | Why the hole gets a mass of 0.53, step by step |
| [docs/comparison.md](docs/comparison.md) | The rules and results of the comparison |
| [docs/breaks.md](docs/breaks.md) | Which conclusions survived the attempts to break them, and the blind test |
| [docs/milestones.md](docs/milestones.md) | Every check and its pass line |
| [data/](data) | Constants with their sources, and the measured dots |
| [qdot/](qdot) | The code |
| [results/](results) | All calculated tables |
| [figures/](figures) | The figures and the script that draws them |
| [tests/](tests) | The tests, with a second solver that works in a different way |

## Changed from version 2

- The matching rule at the wall is solved directly. The matrix solver from version 2 is now the check.
- Only the electron gets a finite wall. The hole keeps a hard wall.
- The attraction can follow the leaking electron, and the polarization term is included.
- An electron that is not held gives an error instead of a hidden gap in the results.
- The sizing curves and CdTe are left out.

Version 2 is still in the [history of this repository](https://github.com/noureslan/quantum-dot-confinement/tree/4afbd63).

## Tools

The calculations use Python with NumPy, SciPy and pandas. I used AI tools for help with the code and the writing.
