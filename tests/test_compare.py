"""Milestone 4: the fast comparison must equal the plain model, and follow its rules."""

import numpy as np
import pandas as pd
import pytest

from qdot import compare
from qdot.inputs import load_constants, load_measurements, load_scenarios
from qdot.model import MODELS, Settings, errors, predict, summarize

DOTS = load_measurements()
SIZES = DOTS["diameter_nm"].to_numpy()
ENERGIES = DOTS["energy_eV"].to_numpy()
NAMES = list(MODELS)


def settings(**changes):
    return Settings(**({"gap": 1.74, "electron_mass": 0.13, "hole_mass": 0.53,
                        "permittivity": 9.7, "wall_height": 2.63, "outside_mass": 1.0,
                        "outside_permittivity": 2.0} | changes))


def small_grid():
    return compare.Grid(np.array([0.6, 2.63]), np.array([0.13, 1.0]),
                        np.array([0.45, 0.63]), np.array([6.2, 9.7]))


@pytest.mark.parametrize("full", [False, True])
def test_totals_equal_the_plain_model(full):
    part = compare.electron_part(SIZES, 0.13, 1.74, 2.63, 1.0)
    fast = compare.totals(part, SIZES, 1.74, 0.53, 9.7, 2.0, full)
    plain = [[predict(d, m, settings(), full).total for d in SIZES] for m in NAMES]
    assert fast == pytest.approx(np.array(plain), abs=1e-12)


def test_every_row_of_a_scan_equals_the_plain_model():
    table = compare.scan(SIZES, ENERGIES, 0.13, 1.74, small_grid(), 2.0)
    assert len(table) == 32
    for _, row in table.iterrows():
        s = settings(wall_height=row.wall, outside_mass=row.outside_mass,
                     hole_mass=row.hole_mass, permittivity=row.permittivity)
        for name in NAMES:
            e = errors(SIZES, ENERGIES, name, s, row.full)
            assert (row[f"average_{name}"], row[f"signed_{name}"]) == pytest.approx(summarize(e))
            assert row[f"power_{name}"] == pytest.approx(
                compare.power(SIZES, ENERGIES + e, 1.74))


def test_hole_mass_cancels_in_question_1():
    """Exit test of the plan."""
    direct = compare.effect_map(SIZES, 0.13, 1.74, [2.63], [1.0])[0, 0]
    for hole_mass in (0.45, 0.53, 0.63):
        s = settings(hole_mass=hole_mass)
        gap = [predict(d, "mass", s, False).total - predict(d, "wall", s, False).total
               for d in SIZES]
        assert gap == pytest.approx(direct, abs=1e-12)


def test_grid_covers_the_whole_ranges():
    constants = load_constants()
    grid = compare.make_grid(constants, 0.13)
    assert (grid.walls[0], grid.walls[-1]) == pytest.approx((0.6, 8.9))
    assert (grid.outside_masses[0], grid.outside_masses[-1]) == pytest.approx((0.13, 1.0))
    assert (grid.hole_masses[0], grid.hole_masses[-1]) == pytest.approx((0.45, 0.63))
    assert (grid.permittivities[0], grid.permittivities[-1]) == pytest.approx((6.2, 9.7))
    assert compare.make_grid(constants, 0.11).outside_masses[0] == pytest.approx(0.11)
    fine = compare.make_grid(constants, 0.13, 2)
    assert fine.walls[::2] == pytest.approx(grid.walls)


def test_power_of_a_known_law():
    d = np.array([2.0, 3.0, 5.0])
    assert compare.power(d, 1.74 + 4 / d**1.5, 1.74) == pytest.approx(1.5)
    assert np.isnan(compare.power(d, np.array([1.7, 2.0, 2.0]), 1.74))


@pytest.mark.parametrize("values, answer", [
    ([0.03, 0.2], "wall"), ([0.02, 0.2], "mixed"), ([-0.03, -0.1], "mass"),
    ([-0.02, 0.02], "tie"), ([-0.05, 0.05], "mixed"), ([np.nan, 0.2], "no bound state")])
def test_verdict(values, answer):
    assert compare.verdict(values) == answer


@pytest.mark.parametrize("average, best, closer", [
    ([0.4, 0.2, 0.10, 0.06], "both", "wall"), ([0.4, 0.2, 0.08, 0.06], "tie", "wall"),
    ([0.4, 0.05, 0.10, 0.09], "mass", "mass"), ([0.4, 0.11, 0.10, 0.2], "tie", "tie"),
    ([0.4, 0.2, np.nan, 0.1], "no bound state", "no bound state")])
def test_best_model_and_closer_repair(average, best, closer):
    assert compare.best_model(np.array(average)) == best
    assert compare.closer_repair(np.array(average)) == closer


def test_no_bound_state_is_counted():
    grid = compare.Grid(np.array([0.05]), np.array([0.13]), np.array([0.53]), np.array([9.7]))
    table = compare.scan(SIZES, ENERGIES, 0.13, 1.74, grid, 2.0)
    assert (table["best"] == "no bound state").all()
    part = compare.digest(table).set_index("model")
    assert (part.loc["wall", "no_result"] == 1).all()
    assert (part.loc["mass", "no_result"] == 0).all()


def test_boundary_is_where_the_verdict_changes():
    wall = compare.boundary(SIZES, 0.13, 1.74, 0.13, compare.TIE, np.min, 0.6)
    below, above = compare.effect_map(SIZES, 0.13, 1.74, [wall * 0.99, wall * 1.01], [0.13])[:, 0]
    assert (compare.verdict(below), compare.verdict(above)) == ("wall", "mixed")


def test_size_sets():
    sets = compare.size_sets(DOTS)
    assert [len(d) for d, _ in sets.values()] == [9, 8, 8, 6, 9, 9, 9, 9, 4, 5]
    ms, tem = sets["mass spectrometry, 8 dots"], sets["microscope, 8 dots"]
    assert (ms[1] == tem[1]).all()
    shifted = [name for name in sets if "smaller" in name or "larger" in name]
    for name in shifted:
        sign = -1 if "smaller" in name else 1
        assert (sign * (sets[name][0] - SIZES) > 0).all()
    assert sets["microscope, 8 dots"][0].mean() == pytest.approx(
        ms[0].mean() - (SIZES[0] - sets[shifted[0]][0][0]))


def test_random_sizes_centre_on_the_printed_sizes():
    dots = DOTS.assign(diameter_error_nm=1e-6)
    s = dict(electron_mass=0.13, gap=1.74, wall=2.63, outside_mass=1.0, hole_mass=0.53,
             permittivity=9.7, outside_permittivity=2.0)
    average, powers = compare.random_sizes(dots, s, draws=5)
    plain = [summarize(errors(SIZES, ENERGIES, m, settings(), True))[0] for m in NAMES]
    assert average == pytest.approx(np.tile(plain, (5, 1)), abs=1e-3)
    assert powers[:, 0] == pytest.approx(compare.power(SIZES, ENERGIES, 1.74), abs=1e-3)


def test_saved_tables_belong_to_this_code():
    saved = pd.read_csv(compare.RESULTS / "q1_sets.csv", index_col="set")
    for name, s in load_scenarios().iterrows():
        d = compare.effect_map(SIZES, s.electron_mass, 1.74, [s.wall_height], [s.outside_mass])
        assert (saved.loc[name, "smallest"], saved.loc[name, "largest"]) == pytest.approx(
            (d.min(), d.max()))
    rows = pd.read_csv(compare.RESULTS / "q2_all_combinations.csv")
    assert len(rows) == 2 * 4914 and not rows.isna().any().any()
    for _, row in rows.sample(20, random_state=1).iterrows():
        # the table is rounded to five decimals
        s = settings(wall_height=row.wall, outside_mass=row.outside_mass,
                     hole_mass=row.hole_mass, permittivity=row.permittivity)
        for name in NAMES:
            e = errors(SIZES, ENERGIES, name, s, row.full)
            assert row[f"average_{name}"] == pytest.approx(summarize(e)[0], abs=2e-5)
