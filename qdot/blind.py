"""Blind test: predictions written before the measurements were opened.

python -m qdot.blind writes results/blind_predictions.csv from the model alone, and then
compares it with Table S2. The rules are in docs/blind_rules.md.
"""

import numpy as np
import pandas as pd

from .compare import NAMES, POWER_LIMIT, RESULTS, TIE, electron_part, power, totals
from .inputs import DATA, load_constants, load_scenarios

SAVED_NAMES = {"own": "version2"}  # the saved predictions keep the name used when they were made


def predict_sizes(diameters, constants, scenario):
    """Energies for the main run (static permittivity, full electrostatics): (model, dot)."""
    value = constants["value"]
    gap = value["gap_wurtzite"]
    part = electron_part(diameters, scenario.electron_mass, gap, scenario.wall_height,
                         scenario.outside_mass)
    return totals(part, diameters, gap, value["hole_mass"], value["permittivity_static"],
                  value["outside_permittivity"], True)


def score(diameters, energies, predicted, gap):
    """The four tests of docs/blind_rules.md for one parameter set: number and answer."""
    if np.isnan(predicted).any():
        return {name: (np.nan, "cannot be tested") for name in ("B1", "B2", "B3", "B4")}
    error = predicted - energies
    simple, mass, wall, both = np.abs(error).mean(axis=1)
    steeper = min(power(diameters, line, gap) for line in predicted) - power(diameters, energies, gap)
    numbers = {
        "B1": (error[NAMES.index("simple")].min(), error[NAMES.index("simple")].min() > 0),
        "B2": (mass - wall, mass - wall >= TIE),
        "B3": (both - min(simple, mass, wall), both - min(simple, mass, wall) < TIE),
        "B4": (steeper, steeper > POWER_LIMIT),
    }
    return {name: (number, "pass" if good else "fail") for name, (number, good) in numbers.items()}


def compare_with_table(constants):
    """Tests on the unseen dots and, for information, on all five."""
    dots = pd.read_csv(DATA / "blind_measurements.csv")
    gap = constants["value"]["gap_wurtzite"]
    tests, errors = [], []
    for name, scenario in load_scenarios().iterrows():
        for group, part in (("unseen", dots[dots["unseen"] == "yes"]), ("all five", dots)):
            sizes, energies = part["diameter_nm"].to_numpy(), part["energy_eV"].to_numpy()
            predicted = predict_sizes(sizes, constants, scenario)
            for test, (number, answer) in score(sizes, energies, predicted, gap).items():
                tests.append([name, group, test, number, answer])
        for model, line in zip(NAMES, predicted - energies):
            errors.append([name, model, *line])
    pd.DataFrame(tests, columns=["set", "dots", "test", "number", "answer"]).to_csv(
        RESULTS / "blind_tests.csv", index=False, float_format="%.4f")
    pd.DataFrame(errors, columns=["set", "model", *(f"{d}_nm" for d in dots["diameter_nm"])]).to_csv(
        RESULTS / "blind_errors.csv", index=False, float_format="%.4f")


def main():
    constants = load_constants()
    diameters = np.arange(15, 81) / 10
    rows = []
    for name, scenario in load_scenarios().iterrows():
        for diameter, column in zip(diameters, predict_sizes(diameters, constants, scenario).T):
            rows.append([SAVED_NAMES.get(name, name), diameter, *column])
    pd.DataFrame(rows, columns=["set", "diameter_nm", *NAMES]).to_csv(
        RESULTS / "blind_predictions.csv", index=False, float_format="%.4f")
    compare_with_table(constants)


if __name__ == "__main__":
    main()
