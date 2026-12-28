"""A second way to find the level, used only to check qdot/levels.py.

The radial equation is written as a matrix on a grid, from version 2. It never
uses the matching rule. Its error is of order (grid step)^2.
"""

import numpy as np
from scipy.linalg import eigh_tridiagonal

HBAR2_2M0 = 0.0380998212  # typed separately on purpose, eV nm^2


def level(radius, mass_in, mass_out, wall, n_inside=1000, outside=20.0):
    dr = radius / n_inside
    n = n_inside + int(np.ceil(outside / dr))
    r = (np.arange(n) + 0.5) * dr
    faces = np.arange(n + 1) * dr
    mass = np.where(np.arange(n + 1) < n_inside, mass_in, mass_out).astype(float)
    mass[n_inside] = 0.5 * (mass_in + mass_out)
    flux = HBAR2_2M0 * faces**2 / (mass * dr**2)
    main = (flux[:-1] + flux[1:]) / r**2 + np.where(r < radius, 0.0, wall)
    side = -flux[1:-1] / (r[:-1] * r[1:])
    return eigh_tridiagonal(main, side, eigvals_only=True, select="i", select_range=(0, 0))[0]


def level_varying_mass(radius, mass, mass_out, wall, gap, **grid):
    energy = 0.0
    for _ in range(60):
        new = level(radius, mass * (1 + energy / gap), mass_out, wall, **grid)
        if abs(new - energy) < 1e-9:
            return new
        energy = 0.5 * (energy + new)
    raise RuntimeError("no convergence")
