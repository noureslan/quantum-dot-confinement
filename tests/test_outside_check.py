"""Outside check 1: 25 numbers from a separate Claude with its own code.

It saw only data/checks/outside_check_1_cases.md. Pass line from the plan: 0.0001 eV.
"""

import json

import pytest

from qdot.electrostatics import attraction_factor, outside_probability
from qdot.inputs import DATA
from qdot.levels import NoBoundState, finite_wall_level, hard_wall_level
from qdot.model import Settings, predict

ANSWERS = json.loads((DATA / "checks" / "outside_check_1.json").read_text())
LIMIT = 1e-4
INF = float("inf")

# radius, mass, wall, outside mass, gap of the growing mass
LEVELS = {
    "L1": (1.35, 0.13, 2.63, 1.0, None), "L2": (1.35, 0.13, 2.63, 1.0, 1.74),
    "L3": (2.55, 0.13, 2.63, 1.0, None), "L4": (2.55, 0.13, 2.63, 1.0, 1.74),
    "L5": (1.35, 0.13, 0.60, 0.13, None), "L6": (1.35, 0.13, 0.60, 0.13, 1.74),
    "L7": (1.90, 0.11, 8.90, 1.0, None), "L8": (1.90, 0.11, 8.90, 1.0, 1.74),
    "L9": (1.35, 0.13, 8.90, 0.13, None), "L10": (1.00, 0.13, 0.60, 0.13, None),
    "L11": (1.35, 0.13, INF, None, 1.74), "L12": (1.00, 0.13, 0.10, 1.0, None),
    "L13": (1.20, 0.13, 0.07, 1.0, None),
}
SETTINGS = Settings(gap=1.74, electron_mass=0.13, hole_mass=0.53, permittivity=9.7,
                    wall_height=2.63, outside_mass=1.0, outside_permittivity=2.0)
TOTALS = {"T1": (2.7, "wall", False), "T2": (2.7, "both", False), "T3": (2.7, "wall", True),
          "T4": (5.1, "both", True), "T5": (3.8, "mass", False)}


def solve(name):
    radius, mass, wall, outside_mass, gap = LEVELS[name]
    if wall == INF:
        return hard_wall_level(radius, mass, gap)
    return finite_wall_level(radius, mass, wall, outside_mass, gap)


def test_every_answer_is_compared():
    assert len(ANSWERS) == len(LEVELS) + 3 + 4 + len(TOTALS) == 25


@pytest.mark.parametrize("name", LEVELS)
def test_levels(name):
    if ANSWERS[name] == "none":
        with pytest.raises(NoBoundState):
            solve(name)
    else:
        assert solve(name).energy == pytest.approx(ANSWERS[name], abs=LIMIT)


@pytest.mark.parametrize("name", ["P1", "P4", "P5"])
def test_outside_probability(name):
    assert outside_probability(solve("L" + name[1:])) == pytest.approx(ANSWERS[name], abs=LIMIT)


@pytest.mark.parametrize("name", ["F0", "F1", "F4", "F5"])
def test_attraction_factor(name):
    electron = hard_wall_level(1.35, 0.13) if name == "F0" else solve("L" + name[1:])
    hole = hard_wall_level(electron.radius, 0.53)
    assert attraction_factor(electron, hole) == pytest.approx(ANSWERS[name], abs=LIMIT)


@pytest.mark.parametrize("name", TOTALS)
def test_totals(name):
    diameter, model, full = TOTALS[name]
    assert predict(diameter, model, SETTINGS, full).total == pytest.approx(ANSWERS[name], abs=LIMIT)
