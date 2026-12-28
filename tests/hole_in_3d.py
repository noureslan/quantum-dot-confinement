"""A second way to find the blended-hole level, used only as a check.

It takes the hole Hamiltonian in x, y, z and lets the computer find the lowest
wave in a sphere of radius 1. It never separates heavy from light holes, never
splits the wave by angle and never uses a Bessel function.

    H = (hbar^2 / 2 m0) [ (g1 + 5 g / 2) k^2 - 2 g (k . J)^2 ],  J = 3/2

With the split-off band (I = 1, spin 1/2, splitting d in the same units):

    H = (hbar^2 / 2 m0) [ (g1 + 4 g) k^2 - 6 g (k . I)^2 ] + (d / 3)(1 - I . sigma)

The trial waves are (1 - r^2) x^a y^b z^c. All integrals are exact.
"""

from itertools import product

import numpy as np
from scipy.linalg import eigh
from scipy.special import gammaln


def spin(j):
    m = np.arange(j, -j - 1, -1)
    raising = np.diag(np.sqrt(j * (j + 1) - m[1:] * (m[1:] + 1)), 1)
    return (raising + raising.T) / 2, (raising - raising.T) / 2j, np.diag(m)


def sphere_integral(a, b, c):
    """Integral of x^a y^b z^c over the unit ball."""
    if a % 2 or b % 2 or c % 2:
        return 0.0
    logs = sum(gammaln((p + 1) / 2) for p in (a, b, c)) - gammaln((a + b + c + 3) / 2)
    return 2 * np.exp(logs) / (a + b + c + 3)


def times_edge(p):
    """(1 - x^2 - y^2 - z^2) times the monomial p, as {powers: factor}."""
    out = {p: 1.0}
    for axis in range(3):
        q = list(p)
        q[axis] += 2
        out[tuple(q)] = -1.0
    return out


def derivative(poly, axis):
    out = {}
    for p, factor in poly.items():
        if p[axis]:
            q = list(p)
            q[axis] -= 1
            out[tuple(q)] = out.get(tuple(q), 0) + factor * p[axis]
    return out


def lowest_levels(g1, g, degree, parity=0, split_off=None, count=8):
    """Energies in units of hbar^2 / (2 m0 R^2), lowest first."""
    powers = [p for p in product(range(degree + 1), repeat=3)
              if sum(p) <= degree and sum(p) % 2 == parity]
    waves = [times_edge(p) for p in powers]
    slopes = [[derivative(w, axis) for w in waves] for axis in range(3)]
    table = {}

    def overlap(left, right):
        total = 0.0
        for p, x in left.items():
            for q, y in right.items():
                key = (p[0] + q[0], p[1] + q[1], p[2] + q[2])
                if key not in table:
                    table[key] = sphere_integral(*key)
                total += x * y * table[key]
        return total

    n = len(waves)
    norm = np.array([[overlap(a, b) for b in waves] for a in waves])
    if split_off is None:
        J, start, coupling = spin(1.5), g1 + 2.5 * g, g
        constant = np.zeros((4, 4))
    else:
        one, half = spin(1), spin(0.5)
        J = [np.kron(i, np.eye(2)) for i in one]
        start, coupling = g1 + 4 * g, 3 * g
        dot = sum(np.kron(i, 2 * s) for i, s in zip(one, half))
        constant = split_off / 3 * (np.eye(6) - dot)
    size = len(J[0])
    H = np.kron(norm, constant).astype(complex)
    for i, j in product(range(3), repeat=2):
        kinetic = np.array([[overlap(a, b) for b in slopes[j]] for a in slopes[i]])
        spin_part = (i == j) * start * np.eye(size) - coupling * (J[i] @ J[j] + J[j] @ J[i])
        H += np.kron(kinetic, spin_part)
    # scale the trial waves first, so that the overlap matrix is well behaved
    values, vectors = np.linalg.eigh(norm)
    keep = values > 1e-13 * values[-1]
    change = np.kron(vectors[:, keep] / np.sqrt(values[keep]), np.eye(size))
    return eigh(change.conj().T @ H @ change, eigvals_only=True)[:count]
