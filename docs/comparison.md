# The comparison of the four models

Run `python -m qdot.compare` (about 20 seconds). It writes every table in `results/`.

## Rules

**From the plan:**

- The three questions stay separate: size of the effect, agreement and trend.
- A difference below 0.03 eV is a tie.
- "Walls remove more" is said only where it holds for all nine dots.
- A model passes the trend test if its power is within 0.2 of the measured power, with the same sizes for both.
- The main result uses full electrostatics.

**Chosen here, because the plan left them open [I]:**

- A model is "clearly best" only if its average error beats every other model by 0.03 eV or more.
- The grid has 13 wall heights (0.6 to 8.9 eV), 9 outside masses (same as inside, up to 1), 7 hole masses (0.45 to 0.63) and 6 permittivities (6.2 to 9.7). That gives 4,914 combinations. The finer grid halves every step.
- The shared size shift is 0.39 nm, and the proportional shift is 9%. These are the average differences between the two size methods.
- The map of question 1 runs up to a wall of 60 eV, and the search for the flip up to 1,000 eV, only to find where the answer changes.
- Separate size errors use the printed ± as the width of a bell curve, 2,000 draws. The printed ± is mostly a spread of sizes, so this overstates the error.

A share such as "56% of the combinations" describes the grid. It is **not a probability**, because it is not known which constants are more likely.

## Question 1: size of the effect

| Set | Walls remove more by | Verdict |
| --- | --- | --- |
| Norris and Bawendi | 0.091 to 0.288 eV | Wall |
| Laheld and Einevoll | 0.104 to 0.453 eV | Wall |
| My own set | 0.142 to 0.481 eV | Wall |

A leaking electron is also attracted less, which gives back part of the energy. After that, the walls still remove more in all three sets, by at least 0.074 eV.

For an electron mass of 0.13, the answer changes with wall height:

| Outside mass | Walls remove more, all nine dots | The two are equal, depending on the dot | Varying mass removes more, all nine dots |
| --- | --- | --- | --- |
| 0.13 | Below 2.2 eV | 2.8 to 4.6 eV | Above 13.5 eV |
| 0.2 | Below 3.5 eV | 4.4 to 7.3 eV | Above 21 eV |
| 0.3 | Below 5.3 eV | 6.7 to 11 eV | Above 33 eV |
| 0.5 | Below 9.1 eV | 11 to 19 eV | Above 55 eV |
| 1 | Below 18 eV | 23 to 39 eV | Above 111 eV |

The first and last columns include the 0.03 eV rule. Walls above 8.9 eV are outside every source and only show where the answer would flip.

The hole mass cancels: masses of 0.45 and 0.63 give the same difference, to rounding.

## Question 2: agreement

Nine dots, full electrostatics, all 4,914 combinations:

| Model | Average error, lowest / middle / highest (eV) | Average signed error (eV) | Clearly best |
| --- | --- | --- | --- |
| simple | 0.39 / 0.46 / 0.53 | +0.39 to +0.53 | Never |
| mass | 0.15 / 0.22 / 0.29 | +0.15 to +0.29 | 4 combinations (0.08%) |
| wall | 0.03 / 0.11 / 0.38 | −0.22 to +0.38 | Never |
| both | 0.03 / 0.08 / 0.23 | −0.22 to +0.23 | 56% |

The other 44% are ties. The four combinations where the varying mass wins have a wall of 0.6 or 0.75 eV, an outside mass of 0.77 or 1, a hole mass of 0.60 or 0.63 and a permittivity of 6.2.

Without the 0.03 eV rule, the lowest average error goes to both corrections in 3,508 combinations, the wall in 1,384, the varying mass in 22 and the simple model in none. So the wall alone is never clearly best, but it is often the lowest by a small margin.

Comparing the two single corrections, the wall is closer to the measurements in 78% of the combinations, the varying mass in 8%, and 14% are ties. The varying mass is closer where a high wall goes with a light outside mass. In four of the 4,914 combinations it is closer because a very low wall removes too much.

In the three sets, the errors of all models change with size. They are most positive for the smallest dot and lowest for the two largest.

## Question 3: trend

The measured power is 1.22. The models give 1.62 to 2.22. **No model passes in any combination.** With microscope sizes the measured power is 1.49, and 8% (wall) and 6% (both) of the combinations pass.

## Does the choice of dots matter?

| Dots and sizes (full electrostatics) | Both clearly best | Tie | Wall closer than mass | Mass closer than wall |
| --- | --- | --- | --- | --- |
| Mass spectrometry, 9 dots | 56% | 44% | 78% | 8% |
| Mass spectrometry, 8 dots | 52% | 47% | 76% | 7% |
| Microscope, same 8 dots | 69% | 31% | 80% | 9% |
| Without the double peaks, 6 dots | 51% | 49% | 78% | 8% |
| All sizes 0.39 nm smaller | 68% | 32% | 80% | 11% |
| All sizes 0.39 nm larger | 29% | 60% | 49% | 17% |
| All sizes 9% smaller | 68% | 32% | 80% | 10% |
| All sizes 9% larger | 32% | 60% | 56% | 13% |
| Electron mass 0.11 | 62% | 38% | 81% | 9% |
| Gap 1.76 eV | 59% | 41% | 80% | 8% |
| Outside permittivity 1 | 59% | 41% | 79% | 8% |
| Outside permittivity 2.5 | 54% | 46% | 78% | 8% |
| Finer grid | 56% | 44% | 80% | 7% |

If the dots are really larger than reported, the preference for the wall becomes much weaker. The varying mass is then clearly best in 12% (shared shift) and 7% (proportional shift) of the combinations.

With a separate random error for each size, fewer than 1% of the draws pass the trend test in any of the three sets (`results/random_sizes.csv`).

Wurtzite and zincblende are listed separately in `results/q2_q3_summary.csv`, as a description only.

## Exit test

| Test | Result |
| --- | --- |
| Every combination has a result or a stated reason | Yes. All 4,914 give a result. In the random-size run, 1.7% of the draws with the Laheld set have a dot too small to hold the electron, and they are counted as "no bound state" |
| A finer grid moves no conclusion | Yes. Shares move by 2 points or less with full electrostatics. Ranges stay the same to 0.01 eV |
| The hole mass cancels in question 1 | Yes |

## Outside check 2

A separate implementation repeated the main tables from `data/checks/outside_check_2_cases.md`. It was written without seeing this code or its results. All counts are identical. Average errors differ by at most 0.00005 eV, which is the rounding of the saved tables. The pass line was 0.001 eV. `tests/test_outside_check_2.py` compares them.

## Limits

- The nine dots are exploratory. Their results were known before the rules were written.
- The trend uses the bulk gap of 1.74 eV for both crystal types.
- The wall height and the outside mass are model choices from papers. I found no measurement of them for these dots.
