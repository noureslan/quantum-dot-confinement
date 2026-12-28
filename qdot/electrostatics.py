"""Attraction between electron and hole, and the polarization term."""

import numpy as np
from scipy.integrate import quad
from scipy.special import hyperu

from .inputs import COULOMB


def _norm(level):
    """Integral of (r psi)^2 over all r, split into inside and outside."""
    k, q, radius = level.k, level.q, level.radius
    inside = radius / 2 - np.sin(2 * k * radius) / (4 * k)
    outside = 0.0 if np.isinf(q) else np.sin(k * radius) ** 2 / (2 * q)
    return inside, outside


def outside_probability(level):
    """Chance of finding the particle outside the dot."""
    inside, outside = _norm(level)
    return outside / (inside + outside)


def _density(level, r):
    if r > level.radius:
        edge = np.sin(level.k * level.radius) ** 2 / sum(_norm(level))
        return edge * np.exp(-2 * level.q * (r - level.radius))
    return np.sin(level.k * r) ** 2 / sum(_norm(level))


def _charge_within(level, r):
    k = level.k
    if r > level.radius:
        inside, outside = _norm(level)
        return 1 - outside * np.exp(-2 * level.q * (r - level.radius)) / (inside + outside)
    return (r / 2 - np.sin(2 * k * r) / (4 * k)) / sum(_norm(level))


def attraction_factor(electron, hole):
    """Average of R / |r_e - r_h|. It is 1.786 when both walls are hard.

    For round clouds the average of 1 / |r_e - r_h| is that of 1 / max(r_e, r_h).
    A hole that leaks out is used only in milestone 5.
    """
    radius = electron.radius

    def integrand(r):
        return (_density(electron, r) * _charge_within(hole, r)
                + _density(hole, r) * _charge_within(electron, r)) / r

    total = quad(integrand, 0, radius)[0]
    if np.isfinite(hole.q):
        if np.isinf(electron.q):
            return attraction_factor(hole, electron)
        total += quad(integrand, radius, np.inf)[0]
    elif np.isfinite(electron.q):
        # integral of exp(-2 q (r - R)) / r from R to infinity
        total += _density(electron, radius) * hyperu(1, 1, 2 * electron.q * radius)
    return radius * total


def attraction(electron, hole, permittivity):
    """Attraction energy in eV, as a positive number to be subtracted."""
    return attraction_factor(electron, hole) * COULOMB / (permittivity * electron.radius)


def polarization(radius, permittivity, outside_permittivity, terms=200):
    """Third term of Brus (1984), Eq. 12, with alpha_n from his Eq. 4.

    Uses the hard-wall wave, as Brus does.
    """
    ratio = permittivity / outside_permittivity
    n = np.arange(1, terms + 1)
    alpha = (ratio - 1) * (n + 1) / (permittivity * (ratio * n + n + 1))
    nodes, weights = np.polynomial.legendre.leggauss(terms * 2)
    s, weights = (nodes + 1) / 2, weights / 2
    density = 2 * np.sin(np.pi * s) ** 2
    average = (s[:, None] ** (2 * n) * (density * weights)[:, None]).sum(axis=0)
    return COULOMB / radius * (alpha * average).sum()
