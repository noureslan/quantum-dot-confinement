"""Energy levels without angular motion (L = 0) of one particle in a sphere.

state=1 is the lowest level. Higher states are used only to check published tables.
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from .inputs import KINETIC


class NoBoundState(Exception):
    """The well is too shallow or too small to hold the particle."""


@dataclass(frozen=True)
class Level:
    """A level and what is needed to draw its wave.

    Inside, r psi = sin(k r). Outside, r psi falls as exp(-q r).
    A hard wall has decay q = infinity.
    """
    energy: float
    radius: float
    k: float
    q: float


def _require_positive(**values):
    for name, value in values.items():
        if not (np.isfinite(value) and value > 0):
            raise ValueError(f"{name} must be a positive number, got {value}")


def _mass_law(mass, gap):
    """Mass inside the dot as a function of the level's energy.

    mass is a number, or already a function that grows with energy.
    With a gap, m(E) = m (1 + E / gap).
    """
    if callable(mass):
        if gap is not None:
            raise ValueError("give a mass function or a gap, not both")
        _require_positive(mass=mass(0.0))
        return mass
    _require_positive(mass=mass)
    if gap is None:
        return lambda energy: mass
    _require_positive(gap=gap)
    return lambda energy: mass * (1 + energy / gap)


def kane_mass(mass, gap, spin_orbit, coupling):
    """Mass law of Norris and Bawendi (1996), Eq. 3, equal to mass at E = 0.

    coupling is their Ep. Their parameter f is fixed by the mass at E = 0.
    """
    _require_positive(mass=mass, gap=gap, spin_orbit=spin_orbit, coupling=coupling)

    def bands(energy):
        return coupling / 3 * (2 / (gap + energy) + 1 / (gap + energy + spin_orbit))

    def law(energy):
        inverse = 1 / mass + bands(energy) - bands(0.0)
        if inverse <= 0:
            raise ValueError(f"the mass law breaks down at {energy} eV")
        return 1 / inverse

    return law


def hard_wall_level(radius, mass, gap=None, state=1):
    """Level for an infinitely high wall: k R = state * pi, with K k^2 = E m(E)."""
    _require_positive(radius=radius)
    law = _mass_law(mass, gap)
    k = state * np.pi / radius
    energy = KINETIC * k**2 / law(0.0)
    if gap is not None:
        # E (1 + E / gap) = energy, positive root
        energy = gap * (np.sqrt(1 + 4 * energy / gap) - 1) / 2
    elif callable(mass):
        # a mass that grows with energy can only lower the level
        energy = brentq(lambda e: e * law(e) - KINETIC * k**2, 0, energy)
    return Level(energy, radius, k, np.inf)


def finite_wall_level(radius, mass, wall, outside_mass, gap=None, state=1):
    """Level for a wall of finite height.

    psi and (1/m) dpsi/dr are continuous at the wall, which gives
    (1 - x cot x) / m(E) = (1 + y) / outside_mass, x = k R, y = q R,
    with x between (state - 1) pi and state pi. Raises NoBoundState if there is none.
    """
    _require_positive(radius=radius, wall=wall, outside_mass=outside_mass)
    law = _mass_law(mass, gap)
    sign = -1 if state % 2 == 0 else 1  # sign of sin x in this range

    def wave_numbers(energy):
        k = np.sqrt(energy * law(energy) / KINETIC)
        q = np.sqrt((wall - energy) * outside_mass / KINETIC)
        return k, q

    def mismatch(energy):  # multiplied by |sin x|
        k, q = wave_numbers(energy)
        x, y = k * radius, q * radius
        inside = (np.sin(x) - x * np.cos(x)) / law(energy)
        return sign * (inside - np.sin(x) * (1 + y) / outside_mass)

    top = min(wall, hard_wall_level(radius, mass, gap, state).energy)
    bottom = np.finfo(float).eps * top
    if state > 1:
        bottom = hard_wall_level(radius, mass, gap, state - 1).energy
    if bottom >= wall or mismatch(top) <= 0:
        raise NoBoundState(f"radius {radius} nm, wall {wall} eV, state {state}")
    energy = brentq(mismatch, bottom, top, xtol=np.finfo(float).eps)
    return Level(energy, radius, *wave_numbers(energy))
