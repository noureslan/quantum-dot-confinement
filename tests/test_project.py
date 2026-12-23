import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1]))

from models import CDSE, MODELS, absorption_energy, electron_energy
from reference import load_measurements, reference_energy, sizing_diameter
from solver import finite_well, finite_well_exact, infinite_well, infinite_well_exact


def test_infinite_well_known_value():
    assert infinite_well_exact(2.0, 0.13) == pytest.approx(0.723, abs=0.001)


@pytest.mark.parametrize("radius", [1.0, 2.0, 4.0])
def test_infinite_well_matches_formula(radius):
    assert infinite_well(radius, 0.13) == pytest.approx(
        infinite_well_exact(radius, 0.13), rel=1e-3)


@pytest.mark.parametrize("radius", [1.0, 2.0, 4.0])
@pytest.mark.parametrize("mass", [0.13, 0.45])
@pytest.mark.parametrize("barrier", [1.63, 2.63, 3.63])
def test_finite_well_matches_boundary_condition(radius, mass, barrier):
    assert finite_well(radius, mass, 1.0, barrier) == pytest.approx(
        finite_well_exact(radius, mass, 1.0, barrier), rel=1e-3)


def test_high_wall_gives_infinite_well():
    assert finite_well_exact(2.0, 0.13, 0.13, 1e6) == pytest.approx(
        infinite_well_exact(2.0, 0.13), rel=5e-3)


def test_halving_the_grid_changes_nothing():
    coarse = finite_well(1.5, 0.13, 1.0, 2.63, n_inside=400)
    fine = finite_well(1.5, 0.13, 1.0, 2.63, n_inside=800)
    assert coarse == pytest.approx(fine, abs=1e-4)


def test_varying_mass_matches_closed_form():
    # For infinite walls E (1 + E/Eg) = E0 can be solved by hand.
    e0 = infinite_well_exact(1.5, CDSE.m_electron)
    exact = CDSE.gap * (np.sqrt(1 + 4 * e0 / CDSE.gap) - 1) / 2
    assert electron_energy(1.5, CDSE, varying_mass=True) == pytest.approx(exact, rel=1e-4)


def test_brus_known_value():
    assert absorption_energy(3.0, "brus") == pytest.approx(3.22, abs=0.01)


@pytest.mark.parametrize("model", MODELS)
def test_large_dot_tends_to_bulk_gap(model):
    assert absorption_energy(60.0, model) == pytest.approx(CDSE.gap, abs=0.02)


def test_sizing_curve_can_be_inverted():
    energy = reference_energy(3.0, "Yu CdSe")
    assert sizing_diameter(1239.84 / energy, "Yu CdSe") == pytest.approx(3.0, abs=1e-3)


def test_every_measurement_is_complete():
    data = load_measurements()
    assert len(data) == 9
    assert not data.drop(columns=["tem_diameter_nm", "tem_error_nm"]).isna().any().any()
    assert data["tem_diameter_nm"].notna().sum() == 8  # one dot has no TEM size
    assert (data["diameter_nm"] > 0).all()
