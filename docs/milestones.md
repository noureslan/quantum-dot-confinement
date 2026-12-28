# Checks and results, milestone by milestone

The project was built in steps, and each step had to pass its checks.

| Milestone | What it did | Details |
| --- | --- | --- |
| 1 | Clean code, with a source for every constant | [model.md](model.md) |
| 2 | The hole and its mass of 0.53 | [hole.md](hole.md) |
| 3 | Published results, repeated with this code | [published.md](published.md) |
| 4 | The fair comparison of the four models | [comparison.md](comparison.md) |
| 5 | Trying to break the conclusions, with a blind test | [breaks.md](breaks.md) |
| 6 | An outside check of the main tables, passed, and the report | [report.md](report.md) |

## Milestone 1 result

| Test | Pass line | Result |
| --- | --- | --- |
| Known mistakes caught | All | 14 of 14 |
| New mistakes caught, planted without seeing the tests | At least 9 of 10 | 9 of 10 |
| Constants without a source or a stated fallback | None | None |

The missed mistake let positive and negative errors cancel in the printed table. A test for it was added afterwards, so the score stays 9 of 10.

## Milestone 2 result

| Test | Pass line | Result |
| --- | --- | --- |
| The derivation against a direct solution in x, y and z | Within 1% | Same to five digits |
| Equal hole masses | Give the simple case | Yes, both ways |

## Milestone 4 result

Milestone 5 tested these again. Its verdicts, below, are the final ones.

1. **Size of the effect:** the walls remove more energy in all three sets of constants (two from papers, one from version 2), by 0.09 to 0.48 eV. The answer flips if a high wall goes with a light mass outside.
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
