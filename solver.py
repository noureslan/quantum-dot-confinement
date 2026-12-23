"""Ground-state energy of a particle in a spherical well.

Units: energies in eV, lengths in nm, masses in free-electron masses.
Only the lowest spherically symmetric state is calculated.
"""

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq

HBAR2_2M0 = 0.0380998  # hbar^2 / (2 m0) in eV nm^2


def _lowest_eigenvalue(main, side):
    """Smallest eigenvalue of a symmetric tridiagonal matrix."""
    return eigh_tridiagonal(
        main, side, eigvals_only=True, select="i", select_range=(0, 0)
    )[0]


def infinite_well_exact(radius, mass):
    """Exact ground-state energy for infinitely high walls."""
    return HBAR2_2M0 * np.pi**2 / (mass * radius**2)


def infinite_well(radius, mass, n_points=500):
    """Finite-difference ground-state energy for infinitely high walls.

    Solves -(hbar^2 / 2m) u'' = E u for u(r) = r psi(r), with
    u(0) = u(R) = 0. The two boundary points are not stored.
    """
    dr = radius / (n_points + 1)
    t = HBAR2_2M0 / (mass * dr**2)
    main = 2 * t * np.ones(n_points)
    side = -t * np.ones(n_points - 1)
    return _lowest_eigenvalue(main, side)


def finite_well(radius, mass_in, mass_out, barrier, n_inside=400, outside=3.0):
    """Finite-difference ground-state energy for walls of finite height.

    The mass differs inside and outside, so the kinetic term is written as
    a flux, (r^2 / m) dpsi/dr, evaluated halfway between grid points. This
    keeps psi and (1/m) dpsi/dr continuous at the wall.

    The box is cut off at a distance `outside` (nm) beyond the wall.
    Returns nan if the well holds no bound state.
    """
    dr = radius / n_inside
    n_total = n_inside + int(np.ceil(outside / dr))
    r = (np.arange(n_total) + 0.5) * dr     # grid points
    r_half = np.arange(n_total + 1) * dr    # flux points; r_half[n_inside] = R

    mass_half = np.where(np.arange(n_total + 1) < n_inside, mass_in, mass_out)
    mass_half = mass_half.astype(float)
    mass_half[n_inside] = 0.5 * (mass_in + mass_out)

    flux = HBAR2_2M0 * r_half**2 / (mass_half * dr**2)
    potential = np.where(r < radius, 0.0, barrier)

    main = (flux[:-1] + flux[1:]) / r**2 + potential
    side = -flux[1:-1] / (r[:-1] * r[1:])
    energy = _lowest_eigenvalue(main, side)
    return energy if energy < barrier else np.nan


def finite_well_exact(radius, mass_in, mass_out, barrier):
    """Same energy from the matching condition at r = R.

    Used only to check `finite_well`. Inside psi = sin(kr)/r, outside
    psi = exp(-qr)/r, with psi and (1/m) dpsi/dr continuous at the wall.
    """
    def mismatch(energy):
        k = np.sqrt(energy * mass_in / HBAR2_2M0)
        q = np.sqrt((barrier - energy) * mass_out / HBAR2_2M0)
        inside = k * radius * np.cos(k * radius)
        outside = 1 - (mass_in / mass_out) * (1 + q * radius)
        return inside - outside * np.sin(k * radius)

    upper = min(barrier, infinite_well_exact(radius, mass_in)) * (1 - 1e-10)
    if mismatch(1e-9) * mismatch(upper) > 0:
        return np.nan
    return brentq(mismatch, 1e-9, upper)
