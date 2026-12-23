# Why does the particle-in-a-box model fail for small quantum dots?

The simplest model of a quantum dot, the Brus model, predicts absorption energies that are far too high for small dots. This project tests two possible reasons in CdSe: real walls are not infinitely high, and the electron's effective mass is not constant.

![Energy against diameter](figures/energy_vs_diameter.png)

## Result

| Model | Mean error against 9 measured dots (eV) | Within 0.1 eV of the Yu 2003 curve from |
| --- | --- | --- |
| 1. Brus (infinite walls) | 0.48 | 5.9 nm |
| 2. Varying mass only | 0.25 | 5.2 nm |
| 3. Finite walls only | 0.08 | 2.0 nm (smallest size tested) |
| 4. Both | 0.10 | 2.0 nm (smallest size tested) |

- With the chosen constants, finite walls remove most of the error. Once they are included, the varying mass changes the energy by about 0.05 eV at most.
- **This agreement is not proof.** It depends on the mass assumed outside the dot. With an outside mass of 0.5 instead of 1, the error at 2 nm grows from 0.01 to 0.31 eV.
- **It also depends on the hole mass.** With 0.9 instead of 0.45, the finite-wall error on the measured dots doubles to 0.16 eV, and the varying-mass model does slightly better (0.13 eV).
- The measured sizes matter too. With the electron microscope (TEM) sizes of the same dots, the finite-wall error is 0.03 eV (8 dots).
- With the same choices, CdTe is within 0.1 eV only from 3.9 nm, so the model does not carry over fully.

The full discussion is in the [report](docs/report.md).

## Run it

```bash
pip install -r requirements.txt
pytest
python analysis.py
```

`analysis.py` recreates every figure and table in a few seconds.

## Files

| File | Contents |
| --- | --- |
| `solver.py` | Infinite and finite spherical wells, solved numerically and checked against exact results |
| `models.py` | The four models and the material constants |
| `reference.py` | Published sizing curves and measured data |
| `analysis.py` | Figures and error tables |
| `tests/` | Checks of the solver, models and data |
| `data/` | Measurements and [sources](data/SOURCES.md) |
| `docs/` | [Report](docs/report.md) and [derivation](docs/derivation.md) |

## Use of AI

The code and the first draft of the text were written with an AI assistant (Claude). I am working through the derivations and the code myself.
