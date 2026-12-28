"""Outside check 2: the main tables from a separate Claude with its own code.

It saw only data/checks/outside_check_2_cases.md and the dots. Pass line: 0.001 eV.
"""

import json

import pandas as pd
import pytest

from qdot.compare import NAMES, RESULTS
from qdot.inputs import DATA
from qdot.levels import finite_wall_level, hard_wall_level, kane_mass

THEIRS = json.loads((DATA / "checks" / "outside_check_2.json").read_text())
SETS = {"N": "norris", "L": "laheld", "T": "version2"}
LIMIT = 1e-3


def saved(name, *index):
    table = pd.read_csv(RESULTS / f"{name}.csv")
    return table.set_index(list(index)) if index else table


def test_average_signed_and_power():
    ours = saved("q2_sets", "set", "permittivity", "electrostatics", "model")
    assert len(THEIRS["table"]) == len(ours) == 48
    for key, numbers in THEIRS["table"].items():
        letter, permittivity, run, model = key.split("|")
        row = ours.loc[(SETS[letter], float(permittivity), run, model)]
        assert list(row[["average", "signed", "power"]]) == pytest.approx(numbers, abs=LIMIT)


def test_measured_power():
    ours = saved("q2_q3_summary").groupby("case")["power_measured"].first()
    assert ours["mass spectrometry, 9 dots"] == pytest.approx(THEIRS["measured_power"]["ms9"], abs=LIMIT)
    assert ours["microscope, 8 dots"] == pytest.approx(THEIRS["measured_power"]["tem8"], abs=LIMIT)


def test_size_of_the_effect():
    ours = saved("q1_sets", "set")
    for letter, numbers in THEIRS["effect"].items():
        assert list(ours.loc[SETS[letter], ["smallest", "largest"]]) == pytest.approx(numbers, abs=LIMIT)


def test_where_the_answer_flips():
    ours = saved("q1_boundaries", "electron_mass", "outside_mass")
    for outside_mass, numbers in THEIRS["flip"].items():
        row = ours.loc[(0.13, float(outside_mass)), ["equal_first_dot", "equal_last_dot"]]
        assert list(row) == pytest.approx(numbers, abs=LIMIT)


def test_whole_grid():
    ours = saved("q2_all_combinations")
    ours = ours[ours["full"]]
    theirs = THEIRS["grid"]
    counts = ours["best"].value_counts()
    assert {k: counts.get(k, 0) for k in [*NAMES, "tie"]} == theirs["best"]
    counts = ours["closer"].value_counts()
    assert {k: counts[k] for k in ("wall", "mass")} == {k: theirs["closer"][k] for k in ("wall", "mass")}
    for kind in ("average", "power"):
        for name in NAMES:
            column = ours[f"{kind}_{name}"]
            assert [column.min(), column.max()] == pytest.approx(theirs[kind][name], abs=LIMIT)


def test_blind_errors():
    ours = saved("blind_errors", "set", "model")
    assert len(THEIRS["blind"]) == len(ours) == 12
    for key, numbers in THEIRS["blind"].items():
        letter, model = key.split("|")
        assert list(ours.loc[(SETS[letter], model)]) == pytest.approx(numbers, abs=LIMIT)


def test_fuller_mass_rule():
    law = kane_mass(0.13, 1.74, 0.42, 17.5)
    assert hard_wall_level(1.35, law).energy == pytest.approx(THEIRS["kane"]["hard"], abs=LIMIT)
    assert finite_wall_level(1.35, law, 2.63, 1.0).energy == pytest.approx(
        THEIRS["kane"]["finite"], abs=LIMIT)
