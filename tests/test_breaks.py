"""Milestone 5: the changed models and the blind test."""

import hashlib

import numpy as np
import pandas as pd
import pytest

from qdot import blind, breaks, compare
from qdot.electrostatics import attraction_factor, polarization
from qdot.inputs import COULOMB, DATA, load_constants, load_measurements
from qdot.levels import finite_wall_level, hard_wall_level, kane_mass

DOTS = load_measurements()
SIZES, ENERGIES = DOTS["diameter_nm"].to_numpy(), DOTS["energy_eV"].to_numpy()
CASES = breaks.variants(load_constants(), DOTS)


def one_point(case):
    grid = compare.Grid(*(np.array([x]) for x in (2.63, 1.0, 0.53, 9.7)))
    change = CASES[case]
    table = compare.scan(SIZES, ENERGIES, 0.13, change["gap"], grid, 2.0,
                         change.get("rule"), change.get("soft_hole", ()))
    return table[table["full"]].iloc[0]


@pytest.mark.parametrize("case, gap_zb, fuller, soft_simple, soft_both", [
    ("reference", 1.74, False, False, False),
    ("fuller mass rule", 1.74, True, False, False),
    ("soft hole wall, models with a finite wall", 1.74, False, False, True),
    ("soft hole wall, every model", 1.74, False, True, True),
    ("zincblende gap 1.66 eV", 1.66, False, False, False),
    ("fuller rule, soft hole and 1.66 eV", 1.66, True, False, True)])
def test_changed_models_by_hand(case, gap_zb, fuller, soft_simple, soft_both):
    row = one_point(case)
    for name, soft in (("simple", soft_simple), ("both", soft_both)):
        errors = []
        for size, energy, structure in zip(SIZES, ENERGIES, DOTS["structure"]):
            gap = gap_zb if structure == "zincblende" else 1.74
            radius = size / 2
            if name == "simple":
                electron = hard_wall_level(radius, 0.13)
            elif fuller:
                electron = finite_wall_level(radius, kane_mass(0.13, gap, 0.42, 17.5), 2.63, 1.0)
            else:
                electron = finite_wall_level(radius, 0.13, 2.63, 1.0, gap)
            hole = (finite_wall_level(radius, 0.53, 2.63, 1.0) if soft
                    else hard_wall_level(radius, 0.53))
            total = (gap + electron.energy + hole.energy + polarization(radius, 9.7, 2.0)
                     - attraction_factor(electron, hole) * COULOMB / (9.7 * radius))
            errors.append(total - energy)
        assert row[f"signed_{name}"] == pytest.approx(np.mean(errors), abs=1e-9)


def test_judge():
    table = pd.DataFrame({"full": True, "best": ["both", "both", "tie", "mass"],
                          "closer": ["wall", "wall", "wall", "mass"]})
    for name, power in zip(compare.NAMES, (2.0, 1.8, 1.7, 1.3)):
        table[f"average_{name}"] = 0.1
        table[f"signed_{name}"] = 0.1
        table[f"power_{name}"] = power
    table.attrs["measured_power"] = 1.2
    answers = [good for _, good in breaks.judge(["wall", "wall", "tie"], table).values()]
    assert answers == [False, True, False, False, True, False]
    assert breaks.judge(["wall"] * 3, table)["1 walls remove more in all sets"] == (3, True)


def test_predictions_and_rules_are_the_ones_saved_before_opening():
    root = DATA.parent
    lines = (root / "results" / "blind_predictions.sha256").read_text().splitlines()[:2]
    for line in lines:
        digest, path = line.split()
        assert hashlib.sha256((root / path).read_bytes()).hexdigest() == digest


def test_blind_measurements_fit_the_number_of_units():
    dots = pd.read_csv(DATA / "blind_measurements.csv")
    density = dots["units"] / dots["diameter_nm"] ** 3
    assert (density / (DOTS["units"] / SIZES**3).mean()).between(0.92, 1.08).all()
    assert (dots["unseen"] == "yes").sum() == 3


def test_score():
    d = np.array([3.0, 4.0, 5.0])
    measured = 1.74 + 3 / d**1.2
    steep = 1.74 + 12 / d**2
    good = np.array([1.74 + factor * (steep - 1.74) for factor in (2, 1.5, 1.2, 1.1)])
    answers = blind.score(d, measured, good, 1.74)
    assert [answers[b][1] for b in ("B1", "B2", "B3", "B4")] == ["pass"] * 4
    bad = np.array([measured - 0.01, measured + 0.01, measured + 0.3, measured + 0.3])
    answers = blind.score(d, measured, bad, 1.74)
    assert [answers[b][1] for b in ("B1", "B2", "B3", "B4")] == ["fail"] * 4
    assert blind.score(d, measured, good * np.nan, 1.74)["B1"][1] == "cannot be tested"
