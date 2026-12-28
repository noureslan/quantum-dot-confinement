import numpy as np
import pytest

import matrix_solver
from qdot.inputs import KINETIC
from qdot.levels import NoBoundState, finite_wall_level, hard_wall_level


def test_kinetic_constant():
    assert KINETIC == pytest.approx(0.0380998212, rel=1e-8)


def test_hard_wall_known_value():
    # pi^2 * 0.0380998212 / (0.13 * 4) worked out by hand
    assert hard_wall_level(2.0, 0.13).energy == pytest.approx(0.723135, abs=1e-6)


def test_hard_wall_scales_as_one_over_radius_squared():
    assert hard_wall_level(1.0, 0.2).energy == pytest.approx(9 * hard_wall_level(3.0, 0.2).energy)


def test_hard_wall_varying_mass_solves_its_own_equation():
    energy = hard_wall_level(1.5, 0.13, gap=1.74).energy
    assert energy * (1 + energy / 1.74) == pytest.approx(hard_wall_level(1.5, 0.13).energy)
    assert energy > 0


@pytest.mark.parametrize("radius", [1.35, 2.55])
@pytest.mark.parametrize("outside_mass", [0.13, 0.5, 1.0])
@pytest.mark.parametrize("wall", [0.6, 2.63, 8.9])
@pytest.mark.parametrize("gap", [None, 1.74])
def test_agrees_with_matrix_solver(radius, outside_mass, wall, gap):
    level = finite_wall_level(radius, 0.13, wall, outside_mass, gap)
    if gap is None:
        other = matrix_solver.level(radius, 0.13, outside_mass, wall)
    else:
        other = matrix_solver.level_varying_mass(radius, 0.13, outside_mass, wall, gap)
    assert level.energy == pytest.approx(other, rel=1e-3)


@pytest.mark.parametrize("gap", [None, 1.74])
def test_wave_and_flux_are_continuous(gap):
    radius, mass, outside_mass = 1.7, 0.13, 0.4
    level = finite_wall_level(radius, mass, 2.0, outside_mass, gap)
    inside_mass = mass * (1 + level.energy / gap) if gap else mass
    step = 1e-5

    def psi_in(r):
        return np.sin(level.k * r) / r

    def psi_out(r):
        return np.sin(level.k * radius) * np.exp(-level.q * (r - radius)) / r

    slope_in = (psi_in(radius + step) - psi_in(radius - step)) / (2 * step)
    slope_out = (psi_out(radius + step) - psi_out(radius - step)) / (2 * step)
    assert slope_in / inside_mass == pytest.approx(slope_out / outside_mass, rel=1e-6)
    assert KINETIC * level.k**2 / inside_mass == pytest.approx(level.energy)
    assert KINETIC * level.q**2 / outside_mass == pytest.approx(2.0 - level.energy)


def test_equal_masses_give_the_textbook_rule():
    level = finite_wall_level(1.5, 0.3, 1.0, 0.3)
    x, y = level.k * 1.5, level.q * 1.5
    assert x / np.tan(x) == pytest.approx(-y)


def test_very_high_wall_becomes_hard():
    hard = hard_wall_level(2.0, 0.13).energy
    assert finite_wall_level(2.0, 0.13, 1e8, 0.13).energy == pytest.approx(hard, rel=1e-3)


def test_level_rises_with_the_wall():
    energies = [finite_wall_level(1.5, 0.13, wall, 1.0).energy for wall in np.linspace(0.5, 20, 40)]
    assert np.all(np.diff(energies) > 0)


@pytest.mark.parametrize("gap", [None, 1.74])
@pytest.mark.parametrize("wall", [0.3, 0.6, 2.63, 8.9])
def test_level_is_the_ground_state(wall, gap):
    for radius in (1.35, 2.0, 4.0, 10.0):
        level = finite_wall_level(radius, 0.13, wall, 1.0, gap)
        assert 0 < level.energy < wall
        assert 0 < level.k * radius < np.pi
        assert level.q > 0


def test_threshold_for_equal_masses():
    # x = pi / 2 when the level just disappears
    critical = KINETIC * (np.pi / 2) ** 2 / (0.13 * 1.5**2)
    with pytest.raises(NoBoundState):
        finite_wall_level(1.5, 0.13, critical * 0.999, 0.13)
    assert finite_wall_level(1.5, 0.13, critical * 1.001, 0.13).energy < critical * 1.001


def test_threshold_for_different_masses():
    # 1 - x cot x = m / M at the threshold; found here by bisection
    low, high = 1e-6, np.pi / 2
    for _ in range(200):
        middle = (low + high) / 2
        low, high = (middle, high) if 1 - middle / np.tan(middle) < 0.13 else (low, middle)
    critical = KINETIC * low**2 / (0.13 * 1.5**2)
    with pytest.raises(NoBoundState):
        finite_wall_level(1.5, 0.13, critical * 0.999, 1.0)
    finite_wall_level(1.5, 0.13, critical * 1.001, 1.0)


@pytest.mark.parametrize("bad", [0.0, -1.0, np.nan, np.inf])
def test_impossible_inputs_are_refused(bad):
    with pytest.raises(ValueError):
        hard_wall_level(bad, 0.13)
    with pytest.raises(ValueError):
        finite_wall_level(1.5, 0.13, bad, 1.0)
    with pytest.raises(ValueError):
        finite_wall_level(1.5, 0.13, 2.0, bad)
