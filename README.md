# Why does the particle-in-a-box model fail for small quantum dots? (version 3)

This version starts again from sources. Milestones 1 (clean base), 2 (the hole), 3 (published results), 4 (the fair comparison) and 5 (trying to break it) are done. The outside check of milestone 6 passed too: separate code gives the same main tables. Three conclusions of milestone 4 survived and three did not.

- **The model, with a source for every line:** [docs/model.md](docs/model.md)
- **Why the hole gets a mass of 0.53, step by step:** [docs/hole.md](docs/hole.md)
- **Published results we reproduce, and the outside check:** [docs/published.md](docs/published.md)
- **The fair comparison, with its rules and results:** [docs/comparison.md](docs/comparison.md)
- **What survived, and the blind test:** [docs/breaks.md](docs/breaks.md)
- **Every constant, with its range, source and fallback:** [data/constants.csv](data/constants.csv)

## Run it

```bash
pip install -r requirements.txt
python -m pytest
python -m qdot
python -m qdot.compare   # writes results/
python -m qdot.breaks    # milestone 5
python -m qdot.blind     # milestone 5, blind test
python tests/errors/plant.py tests/errors/known.csv   # also independent.csv, hole.csv, published.csv, comparison.csv and breaks.csv
```

The last line plants known mistakes in copies of the project and checks that the tests notice them.

## Files

| Path | Contents |
| --- | --- |
| `qdot/levels.py` | Lowest level for a hard wall and a finite wall, and the "no bound state" case |
| `qdot/electrostatics.py` | Attraction and polarization |
| `qdot/hole.py` | Lowest level of the blended hole |
| `qdot/model.py` | The four models and their errors |
| `qdot/compare.py` | Milestone 4: maps, best model, trend and size errors |
| `qdot/breaks.py`, `qdot/blind.py` | Milestone 5: changed models and the blind test |
| `qdot/inputs.py` | Loads the data files |
| `data/` | Constants, published parameter sets and nine measured batches |
| `tests/` | Tests, with a second solver that works in a different way |
| `tests/errors/` | Lists of planted mistakes |

## Milestone 1 result

| Test | Pass line | Result |
| --- | --- | --- |
| Known mistakes caught | All | 14 of 14 |
| New mistakes caught, planted by a separate Claude that had not seen the tests | At least 9 of 10 | 9 of 10 |
| Constants without a source or a stated fallback | None | None |

The missed mistake let positive and negative errors cancel in the printed table. A test for it was added afterwards, so the score stays 9 of 10.

## Milestone 2 result

| Test | Pass line | Result |
| --- | --- | --- |
| Our derivation against a direct solution in x, y and z | Within 1% | Same to five digits |
| Equal hole masses | Give the simple case | Yes, both ways |

## Milestone 4 result

1. **Size of the effect:** the walls remove more energy in all three sets of constants (two from papers, one ours), by 0.09 to 0.48 eV. The answer flips if a high wall goes with a light mass outside.
2. **Agreement:** the simple model never fits best. A single repair fits clearly best in only 4 of 4,914 combinations of constants. Using both fits clearly best in 56%. The rest are ties.
3. **Trend:** every model changes too steeply with size, in every combination.

## Milestone 5 result

| Conclusion | Verdict |
| --- | --- |
| The finite wall removes more energy in all three sets | Survives |
| The simple model is always too high | Survives |
| The finite wall fits better than the growing mass in most combinations | Survives, only just when all changes are combined |
| A single repair is never clearly best | Fails: rarely, but not never |
| Both repairs are clearly best in most combinations | Fails if the zincblende gap is 1.66 eV |
| No model follows the trend | Fails: three unseen dots do follow it |

## Changed from version 2

- The matching rule at the wall is solved directly. The matrix solver from version 2 is now the check.
- Only the electron gets a finite wall. The hole keeps a hard wall.
- The attraction can follow the leaking electron, and the polarization term is included.
- An electron that is not held gives an error instead of a hidden gap in the results.
- The sizing curves and CdTe are left out.

## Use of AI

The code and text were written with an AI assistant (Claude). NR is working through the derivations and the code.
