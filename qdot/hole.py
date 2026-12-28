"""Lowest level of the blended hole in a sphere with a hard wall.

The steps are in docs/hole.md. The two bulk hole masses are 1 / (g1 - 2 g) for
the heavy hole and 1 / (g1 + 2 g) for the light hole.
"""

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import spherical_jn


def bulk_masses(gamma1, gamma):
    """Heavy and light hole mass of the solid."""
    if not (np.isfinite(gamma1) and 0 <= 2 * gamma < gamma1):
        raise ValueError("the constants must give two positive masses, the heavy one first")
    return 1 / (gamma1 - 2 * gamma), 1 / (gamma1 + 2 * gamma)


def wall_condition(phi, ratio):
    """Zero when both parts of the wave vanish at the wall. phi = k_heavy R."""
    light = np.sqrt(ratio) * phi
    return (spherical_jn(0, phi) * spherical_jn(2, light)
            + spherical_jn(2, phi) * spherical_jn(0, light))


def ground_state_phi(gamma1, gamma):
    """phi in E = K phi^2 / (m_heavy R^2) for the lowest blended level.

    The condition is positive for every phi below pi and negative at the first
    zero of j2, so the lowest root lies between them. It is pi for equal masses.
    """
    heavy, light = bulk_masses(gamma1, gamma)
    if heavy == light:
        return np.pi
    top = brentq(lambda x: spherical_jn(2, x), np.pi, 2 * np.pi)
    return brentq(wall_condition, np.pi, top, args=(light / heavy,))


def equivalent_mass(gamma1, gamma):
    """Mass of a simple particle whose lowest level has the same energy."""
    heavy, _ = bulk_masses(gamma1, gamma)
    return heavy * (np.pi / ground_state_phi(gamma1, gamma)) ** 2


def radial_parts(gamma1, gamma, r):
    """L = 0 and L = 2 parts of the wave at r, for R = 1, not normalized."""
    heavy, light = bulk_masses(gamma1, gamma)
    phi = ground_state_phi(gamma1, gamma)
    other = np.sqrt(light / heavy) * phi
    mix = spherical_jn(2, phi) / spherical_jn(2, other)  # the L = 2 part vanishes at the wall
    zero = spherical_jn(0, phi * r) + mix * spherical_jn(0, other * r)
    two = spherical_jn(2, phi * r) - mix * spherical_jn(2, other * r)
    return zero, two


def s_share(gamma1, gamma):
    """Share of the hole wave with L = 0. The rest has L = 2."""
    def weight(r, part):
        return (radial_parts(gamma1, gamma, r)[part] * r) ** 2

    zero, two = (quad(weight, 0, 1, args=(part,))[0] for part in (0, 1))
    return zero / (zero + two)
