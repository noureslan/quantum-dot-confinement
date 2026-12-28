import numpy as np
import pytest

from qdot.electrostatics import (attraction, attraction_factor, outside_probability,
                                 polarization)
from qdot.inputs import COULOMB
from qdot.levels import finite_wall_level, hard_wall_level

HOLE = hard_wall_level(1.5, 0.53)


def cloud(level, n=200_001, reach=12):
    """Brute-force density on a grid, written without using the module."""
    r = np.linspace(1e-9, level.radius * reach, n)
    q = 1e9 if np.isinf(level.q) else level.q
    u = np.where(r < level.radius, np.sin(level.k * r),
                 np.sin(level.k * level.radius) * np.exp(-q * np.clip(r - level.radius, 0, None)))
    weight = u**2
    return r, weight / weight.sum()


def test_coulomb_constant():
    assert COULOMB == pytest.approx(1.43996455, rel=1e-8)


def test_hard_wall_factor():
    # Wang and Zunger (1996), Eq. 3, print 3.572 for the diameter
    electron = hard_wall_level(1.5, 0.13)
    assert 2 * attraction_factor(electron, HOLE) == pytest.approx(3.572, abs=5e-4)


@pytest.mark.parametrize("wall, outside_mass", [(0.6, 0.13), (2.63, 1.0), (8.9, 1.0)])
def test_leaking_electron_against_brute_force(wall, outside_mass):
    electron = finite_wall_level(1.5, 0.13, wall, outside_mass)
    r, e = cloud(electron)
    _, h = cloud(HOLE)
    within_e, within_h = np.cumsum(e) - e / 2, np.cumsum(h) - h / 2
    expected = 1.5 * ((e * within_h + h * within_e) / r).sum()
    assert attraction_factor(electron, HOLE) == pytest.approx(expected, rel=1e-4)
    assert outside_probability(electron) == pytest.approx(e[r > 1.5].sum(), abs=1e-4)


def test_leaking_weakens_the_attraction():
    hard = attraction_factor(hard_wall_level(1.5, 0.13), HOLE)
    leaking = attraction_factor(finite_wall_level(1.5, 0.13, 2.63, 1.0), HOLE)
    assert leaking < hard


def test_hard_wall_does_not_leak():
    assert outside_probability(HOLE) == 0


def test_two_leaking_particles():
    """Against random points: draw both distances, average R / max(r_e, r_h)."""
    electron = finite_wall_level(1.35, 0.13, 2.63, 1.0)
    hole = finite_wall_level(1.35, 0.53, 2.63, 1.0)
    r = np.linspace(1e-6, 15, 400001)
    draws = np.random.default_rng(0)

    def sample(level):
        inside = np.sin(level.k * r) ** 2
        tail = np.sin(level.k * 1.35) ** 2 * np.exp(-2 * level.q * np.clip(r - 1.35, 0, None))
        total = np.cumsum(np.where(r < 1.35, inside, tail))
        return np.interp(draws.random(1_000_000), total / total[-1], r)

    simulated = (1.35 / np.maximum(sample(electron), sample(hole))).mean()
    assert attraction_factor(electron, hole) == pytest.approx(simulated, abs=2e-3)


def test_soft_hole_limits():
    electron = finite_wall_level(1.5, 0.13, 2.63, 1.0)
    nearly_hard = finite_wall_level(1.5, 0.53, 1e8, 1.0)
    assert attraction_factor(electron, nearly_hard) == pytest.approx(
        attraction_factor(electron, HOLE), abs=1e-4)
    hard = hard_wall_level(1.5, 0.13)
    assert attraction_factor(hard, electron) == attraction_factor(electron, hard)


def test_attraction_by_hand():
    # 1.786 * 1.43996 / (9.7 * 1.5)
    assert attraction(hard_wall_level(1.5, 0.13), HOLE, 9.7) == pytest.approx(0.17676, abs=5e-5)


@pytest.mark.parametrize("permittivity, printed", [(3.7, 0.06), (5.7, 0.05), (10.9, 0.03), (15.6, 0.02)])
def test_polarization_in_brus_table_2(permittivity, printed):
    # ZnO, CdS, GaAs and InSb spheres of radius 3 nm in vacuum, p. 4405
    assert polarization(3.0, permittivity, 1.0) == pytest.approx(printed, abs=0.005)


def test_polarization_vanishes_without_contrast():
    assert polarization(1.5, 5.0, 5.0) == 0


def test_polarization_scales_as_one_over_radius():
    assert polarization(1.0, 9.7, 2.0) == pytest.approx(3 * polarization(3.0, 9.7, 2.0))


def test_polarization_sum_has_converged():
    assert polarization(1.5, 9.7, 2.0) == pytest.approx(polarization(1.5, 9.7, 2.0, terms=400), abs=1e-5)
