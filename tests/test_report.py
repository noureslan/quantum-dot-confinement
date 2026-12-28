"""Numbers in docs/report.md that are not in the saved tables."""

import numpy as np
import pandas as pd
import pytest

from qdot.compare import power
from qdot.electrostatics import outside_probability
from qdot.inputs import DATA, KINETIC, load_constants, load_measurements, load_scenarios
from qdot.levels import finite_wall_level, hard_wall_level
from qdot.model import Settings, predict

GAP = load_constants().loc["gap_wurtzite", "value"]
DOTS = load_measurements()


def flip_wall(diameter, mass, outside_mass):
    """Derivation 5: the wall height at which the two corrections are equal."""
    radius = diameter / 2
    hard = hard_wall_level(radius, mass).energy
    level = hard_wall_level(radius, mass, GAP).energy
    x = np.pi * np.sqrt(level / hard)
    bracket = outside_mass / mass * (1 - x / np.tan(x)) - 1
    return level + KINETIC / (outside_mass * radius**2) * bracket**2


def predicted(diameter, model="both", name="norris", permittivity=9.7):
    row = load_scenarios().loc[name]
    return predict(diameter, model, Settings(
        GAP, row["electron_mass"], 0.53, permittivity, row["wall_height"], row["outside_mass"], 2.0), True)


def test_flip_formula_matches_the_numerical_search():
    table = pd.read_csv(DATA.parent / "results" / "q1_boundaries.csv")
    for _, row in table.iterrows():
        for diameter, column in ((2.7, "equal_first_dot"), (5.1, "equal_last_dot")):
            wall = flip_wall(diameter, row["electron_mass"], row["outside_mass"])
            assert wall == pytest.approx(row[column], abs=0.001)


def test_worked_example():
    hard, level = hard_wall_level(1.35, 0.13).energy, hard_wall_level(1.35, 0.13, GAP).energy
    x = np.pi * np.sqrt(level / hard)
    assert (hard, level) == pytest.approx((1.587, 1.006), abs=0.0006)
    assert (x / np.pi, 1 - x / np.tan(x)) == pytest.approx((0.796, 4.35), abs=0.006)


@pytest.mark.parametrize("name, share, hard, soft", [
    ("norris", 0.025, 1.52, 0.73), ("version2", 0.065, 1.29, 0.46), ("laheld", 0.46, 1.29, 0.51)])
def test_electron_in_a_3_nm_dot(name, share, hard, soft):
    row = load_scenarios().loc[name]
    level = finite_wall_level(1.5, row["electron_mass"], row["wall_height"], row["outside_mass"])
    assert outside_probability(level) == pytest.approx(share, abs=0.0051 if share > 0.1 else 0.00051)
    assert hard_wall_level(1.5, row["electron_mass"]).energy == pytest.approx(hard, abs=0.0051)
    assert level.energy == pytest.approx(soft, abs=0.0051)


@pytest.mark.parametrize("model, parts, total", [
    ("simple", (1.74, 1.88, 0.39, 0.20, 0.06), 3.87), ("both", (1.74, 0.73, 0.39, 0.17, 0.06), 2.75)])
def test_energy_terms_of_the_smallest_dot(model, parts, total):
    p = predicted(2.7, model)
    assert (p.gap, p.electron, p.hole, p.attraction, p.polarization) == pytest.approx(parts, abs=0.0051)
    assert p.total == pytest.approx(total, abs=0.0051)


@pytest.mark.parametrize("diameter, change, limit", [(2.7, 0.06, 0.0051), (5.1, 0.012, 0.00051)])
def test_energy_change_for_a_tenth_of_a_nanometre(diameter, change, limit):
    step = predicted(diameter - 0.05).total - predicted(diameter + 0.05).total
    assert step == pytest.approx(change, abs=limit)


@pytest.mark.parametrize("gap, n", [(1.66, 1.03), (1.74, 1.22), (1.76, 1.28)])
def test_measured_power_depends_on_the_gap(gap, n):
    assert power(DOTS["diameter_nm"].to_numpy(), DOTS["energy_eV"].to_numpy(), gap) == pytest.approx(n, abs=0.0051)
