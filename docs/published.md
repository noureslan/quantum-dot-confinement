# Published results, reproduced with this code

| Published result | Pass line | This code |
| --- | --- | --- |
| Chhabra et al. (1999), Table I: 0.13, 0.61 and 1.52 eV | Same printed digits | 0.1302, 0.6129 and 1.5217 eV |
| Norris and Bawendi (1996), Fig. 6, five radii | Within 0.015 eV | Largest miss 0.006 eV |
| Brus (1984), Table II, three materials | Within 0.01 eV | Largest miss 0.008 eV |

Chhabra et al. also print what a wrong wall rule gives: 0.15, 0.65 and 1.56 eV. This code gives those numbers too when that wrong rule is put in.

## The curve of Norris and Bawendi

The model is rebuilt from their Eqs. 1 to 3 and their constants, in `tests/published.py`. It differs from the model of this project: another band gap (10 K), another electron mass, their full mass law and the three-band hole.

They do not state their permittivity. The value 9.7 was fixed before the run, from Wang and Zunger (1996), p. 9581.

| Radius (nm) | Read off the figure | This code | Constant electron mass | Outside mass 0.5 | Hole mass 0.45 |
| --- | --- | --- | --- | --- | --- |
| 1.50 | 2.627 | −0.006 | +0.081 | +0.089 | +0.051 |
| 1.80 | 2.419 | −0.006 | +0.054 | +0.062 | +0.033 |
| 2.35 | 2.202 | −0.004 | +0.029 | +0.036 | +0.019 |
| 2.80 | 2.102 | −0.003 | +0.018 | +0.025 | +0.013 |
| 3.50 | 2.010 | −0.003 | +0.009 | +0.014 | +0.007 |

The last four columns are the difference from the figure, in eV. All three wrong versions fail.

The figure was read by `tests/digitize_norris_fig6.py` from the image stored in the PDF. The tick marks fit within 0.0015 eV. Two reviewers had read the same curve before, and all three readings agree within 0.002 eV.

## Outside check

A separate implementation started only from a list of 25 cases, `data/checks/outside_check_1_cases.md`, with its own derivation of the wall rule and without seeing this code. The largest difference in energy is 0.000004 eV, and the pass line was 0.0001 eV. Both agree on the three cases without a bound state. Its derivation is in [wall_rule_outside_derivation.md](wall_rule_outside_derivation.md).

## What this does not show

- Reviewers had already reached these numbers, so passing was expected. This tests the code.
- Agreeing with a published model does not make that model right. Norris and Bawendi say themselves that theirs misses the smallest dots.
