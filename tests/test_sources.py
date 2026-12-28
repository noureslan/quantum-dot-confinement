"""Every number must be traceable."""

import ast
import re
from pathlib import Path

import numpy as np
import pytest

from qdot.__main__ import reference_settings
from qdot.inputs import DATA, load_constants, load_measurements, load_scenarios

ROOT = Path(__file__).parents[1]
MODEL_PAGE = (ROOT / "docs" / "model.md").read_text(encoding="utf-8")
PRINTED = (DATA / "tiwari_tables_as_printed.txt").read_text(encoding="utf-8")


def table_rows(first_cell):
    """Cells of the row of docs/model.md that starts with first_cell."""
    rows = re.findall(rf"^\| {first_cell} \|(.*)\|$", MODEL_PAGE, re.M)
    assert len(rows) == 1, first_cell
    return [cell.strip() for cell in rows[0].split("|")]


def test_every_constant_has_label_source_and_fallback():
    constants = load_constants()
    assert not constants.isna().any().any()
    assert constants["label"].isin(["R", "S", "C", "I"]).all()
    assert (constants["low"] <= constants["value"]).all()
    assert (constants["value"] <= constants["high"]).all()


def test_constants_agree_with_the_model_page():
    constants = load_constants()
    for key, row in constants.iterrows():
        value, low, high, label = table_rows(key)
        assert (float(value), float(low), float(high)) == (row["value"], row["low"], row["high"])
        assert label == row["label"]


def test_scenarios_agree_with_the_model_page():
    for name, row in load_scenarios().iterrows():
        *numbers, label = table_rows(name)
        assert [float(n) for n in numbers] == [row["electron_mass"], row["outside_mass"],
                                               row["wall_height"]]
        assert label == row["label"]


def test_reference_settings_use_the_right_constants():
    s = reference_settings(load_constants(), "permittivity_static")
    assert (s.gap, s.electron_mass, s.hole_mass, s.permittivity) == (1.74, 0.13, 0.53, 9.7)
    assert (s.wall_height, s.outside_mass, s.outside_permittivity) == (2.63, 1.0, 2.0)


def test_measurements_equal_the_printed_tables():
    printed, structure = [], None
    for line in PRINTED.splitlines():
        if line in ("wurtzite", "zincblende"):
            structure = line
        elif "eV |" in line:
            energy, _, formula, size, tem = [c.strip() for c in line.split("|")]
            units = re.match(r"\(CdSe\)(\d+)±(\d+)", formula).groups()
            sizes = re.findall(r"[\d.]+", size) + (re.findall(r"[\d.]+", tem) or ["nan"] * 2)
            printed.append((structure, *map(float, [energy.split()[0], *units, *sizes])))
    dots = load_measurements()
    assert len(printed) == len(dots) == 9
    for row, dot in zip(printed, dots.drop(columns="double_peak").itertuples(index=False)):
        assert row[0] == dot[0]
        np.testing.assert_array_equal(row[1:], np.array(dot[1:], float))


def test_double_peaks_are_the_three_named_in_the_paper():
    # Main text: zincblende dots from 2.21 to 2.26 eV
    dots = load_measurements()
    expected = (dots["structure"] == "zincblende") & dots["energy_eV"].between(2.21, 2.26)
    assert ((dots["double_peak"] == "yes") == expected).all()


def test_sizes_follow_from_the_number_of_units():
    dots = load_measurements()
    density = dots["units"] / dots["diameter_nm"] ** 3
    assert (density / density.mean()).between(0.92, 1.08).all()


@pytest.mark.parametrize("path", sorted((ROOT / "qdot").glob("*.py")), ids=lambda p: p.name)
def test_no_unexplained_number_in_the_code(path):
    """Only small whole numbers from the formulas may appear in the code."""
    allowed = {0, 1, 2, 3, 4, 200}  # 200: terms of the polarization sum, tested for convergence
    if path.name == "compare.py":
        # rules, grid steps, plotted ranges and percentiles, explained in docs/comparison.md
        allowed |= {0.03, 0.2, 0.3, 0.5, 5, 6, 7, 9, 13, 41, 50, 60, 81, 95, 1000, 2000}
    if path.name == "blind.py":
        allowed |= {10, 15, 81}  # diameters from 1.5 to 8.0 nm, see docs/blind_rules.md
    numbers = {node.value for node in ast.walk(ast.parse(path.read_text(encoding="utf-8")))
               if isinstance(node, ast.Constant) and type(node.value) in (int, float)}
    assert numbers <= allowed
