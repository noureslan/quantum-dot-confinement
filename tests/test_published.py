"""Milestone 3: published numbers, with the pass lines fixed in the plan."""

import numpy as np
import pandas as pd
import pytest

from published import norris_energy
from qdot.electrostatics import polarization
from qdot.inputs import COULOMB, DATA, KINETIC
from qdot.levels import NoBoundState, finite_wall_level, hard_wall_level, kane_mass

CURVE = pd.read_csv(DATA / "published" / "norris_fig6.csv")
LIMIT = 0.015  # eV


def largest_miss(**options):
    model = np.array([norris_energy(r, **options) for r in CURVE["radius_nm"]])
    return np.abs(model - CURVE["energy_eV"]).max()


@pytest.mark.parametrize("state, printed", [(1, 0.13), (2, 0.61), (3, 1.52)])
def test_chhabra_table_1(state, printed):
    # cond-mat/9902310, Table I: m_in / m_out = 0.1, wall 2.5 eV, radius 4 nm
    assert round(finite_wall_level(4.0, 0.1, 2.5, 1.0, state=state).energy, 2) == printed


def test_chhabra_wrong_wall_rule_gives_their_other_column():
    # Their "partial wavefunction" column: r psi, not psi, has the matched slope,
    # so x cot x / m_in = -y / m_out. They print 0.15, 0.65 and 1.56.
    from scipy.optimize import brentq

    def mismatch(energy):
        x = 4 * np.sqrt(0.1 * energy / KINETIC)
        y = 4 * np.sqrt((2.5 - energy) / KINETIC)
        return x * np.cos(x) / 0.1 + y * np.sin(x)

    levels = np.linspace(0.01, 2.0, 400)
    signs = np.sign([mismatch(e) for e in levels])
    roots = [brentq(mismatch, levels[i], levels[i + 1]) for i in np.flatnonzero(np.diff(signs))]
    assert [round(r, 2) for r in roots[:3]] == [0.15, 0.65, 1.56]


def test_norris_figure_6():
    assert largest_miss() < LIMIT


@pytest.mark.parametrize("wrong", [{"constant_mass": True}, {"outside_mass": 0.5}, {"hole_mass": 0.45}],
                         ids=["constant electron mass", "outside mass 0.5", "hole mass 0.45"])
def test_wrong_versions_miss_figure_6(wrong):
    assert largest_miss(**wrong) > LIMIT


# Brus (1984), Tables I and II, p. 4405, radius 3 nm, spheres in vacuum
@pytest.mark.parametrize("masses, permittivity, printed", [
    ((0.24, 0.45), 3.7, (0.27, -0.24, 0.06)),    # ZnO
    ((0.19, 0.80), 5.7, (0.27, -0.15, 0.05)),    # CdS
    ((0.07, 0.68), 10.9, (0.65, -0.08, 0.03))])  # GaAs
def test_brus_table_2(masses, permittivity, printed):
    kinetic = sum(hard_wall_level(3.0, m).energy for m in masses)
    coulomb = -1.8 * COULOMB / (permittivity * 3.0)
    assert (kinetic, coulomb, polarization(3.0, permittivity, 1.0)) == pytest.approx(printed, abs=0.01)


def test_kane_mass_starts_at_the_band_edge_and_grows():
    law = kane_mass(0.11, 1.839, 0.42, 17.5)
    assert law(0.0) == pytest.approx(0.11)
    assert law(1.5) == pytest.approx(0.19192, abs=1e-5)  # value of the second review
    assert law(1.5) > law(0.5) > law(0.0)


def test_kane_mass_reports_its_own_breakdown():
    with pytest.raises(ValueError):
        kane_mass(0.13, 1.74, 0.42, 17.5)(20.0)


def test_mass_function_and_gap_give_the_same_level():
    law = lambda energy: 0.13 * (1 + energy / 1.74)  # noqa: E731
    for level, args in ((hard_wall_level, ()), (finite_wall_level, (2.63, 1.0))):
        by_function = level(1.5, law, *args).energy
        by_gap = level(1.5, 0.13, *args, gap=1.74).energy
        assert by_function == pytest.approx(by_gap, rel=1e-10)


def test_higher_state_needs_a_higher_wall():
    finite_wall_level(1.5, 0.13, 2.0, 1.0, state=1)
    with pytest.raises(NoBoundState):
        finite_wall_level(1.5, 0.13, 1.0, 1.0, state=2)
