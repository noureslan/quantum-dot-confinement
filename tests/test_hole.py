import numpy as np
import pytest

from hole_in_3d import lowest_levels
from qdot.hole import (bulk_masses, equivalent_mass, ground_state_phi, radial_parts, s_share,
                       wall_condition)
from qdot.inputs import KINETIC, load_constants

G1, G = 2.04, 0.58


def test_constants_are_the_unrounded_ones():
    value = load_constants()["value"]
    assert (value["gamma1"], value["gamma"], value["split_off"]) == (G1, G, 0.42)


def test_bulk_masses_printed_by_norris_and_bawendi():
    heavy, light = bulk_masses(G1, G)
    assert (round(heavy, 2), round(light, 2)) == (1.14, 0.31)


@pytest.mark.parametrize("g1, g", [(G1, G), (1.66, 0.41), (2.1, 0.55), (2.52, 0.83), (3.0, 1.2), (2.0, 0.1)])
def test_two_ways_agree(g1, g):
    """The exit test of milestone 2 asks for 1%. The two ways do far better."""
    heavy, _ = bulk_masses(g1, g)
    derived = ground_state_phi(g1, g) ** 2 / heavy
    assert lowest_levels(g1, g, degree=6)[0] == pytest.approx(derived, rel=1e-3)


def test_equal_masses_give_the_simple_case_both_ways():
    assert ground_state_phi(1.9, 0) == pytest.approx(np.pi)
    assert equivalent_mass(1.9, 0) == pytest.approx(1 / 1.9)
    assert lowest_levels(1.9, 0, degree=6)[0] == pytest.approx(1.9 * np.pi**2, rel=1e-5)


def test_nearly_equal_masses_are_smooth():
    assert ground_state_phi(1.9, 1e-6) == pytest.approx(np.pi, abs=1e-4)


def test_the_level_is_fourfold_and_lowest():
    even, odd = lowest_levels(G1, G, 6), lowest_levels(G1, G, 5, parity=1)
    assert even[:4] == pytest.approx([even[0]] * 4)
    assert even[4] > 1.5 * even[0]
    assert odd[0] > even[0]


def test_no_lower_root():
    ratio = 0.275
    phi = ground_state_phi(G1, G)
    assert wall_condition(phi, ratio) == pytest.approx(0, abs=1e-12)
    assert np.all(wall_condition(np.linspace(0.01, phi * 0.999, 2000), ratio) > 0)


def test_model_uses_the_derived_mass():
    assert round(equivalent_mass(G1, G), 2) == load_constants()["value"]["hole_mass"]
    assert equivalent_mass(G1, G) == pytest.approx(0.5264, abs=1e-4)


def test_low_end_of_the_range_comes_from_fu_wang_zunger():
    # Table I, p. 9976: calculated for the solid, not fitted to dots
    low = load_constants()["low"]["hole_mass"]
    assert low <= equivalent_mass(2.52, 0.83) == pytest.approx(low, abs=0.01)


def test_wave_vanishes_at_the_wall():
    assert radial_parts(G1, G, 1.0) == pytest.approx((0, 0), abs=1e-12)


def test_shares_of_the_wave():
    assert s_share(G1, G) == pytest.approx(0.947, abs=1e-3)
    assert s_share(1.9, 0) == pytest.approx(1)


@pytest.mark.parametrize("radius", [1.35, 2.55])
def test_third_band_is_a_small_correction(radius):
    split = load_constants()["value"]["split_off"]
    with_it = lowest_levels(G1, G, 6, split_off=split / KINETIC * radius**2)[0]
    without = lowest_levels(G1, G, 6)[0]
    change = (with_it - without) * KINETIC / radius**2
    assert -0.0045 < change < 0


def test_a_far_away_third_band_does_nothing():
    assert lowest_levels(G1, G, 6, split_off=1e6)[0] == pytest.approx(lowest_levels(G1, G, 6)[0], rel=1e-3)


@pytest.mark.parametrize("g1, g", [(1.0, 0.5), (1.0, -0.1), (np.nan, 0.1), (np.inf, 0.1)])
def test_impossible_constants_are_refused(g1, g):
    with pytest.raises(ValueError):
        bulk_masses(g1, g)
