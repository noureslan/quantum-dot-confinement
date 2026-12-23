"""Four models of the first absorption energy of a spherical quantum dot.

                      constant mass    energy-dependent electron mass
    infinite walls    brus             mass
    finite walls      walls            both

All four use the same electron-hole attraction term, so differences between
them come only from the walls and the mass.
"""

from dataclasses import dataclass

import numpy as np

from solver import finite_well, infinite_well

COULOMB = 1.43996       # e^2 / (4 pi eps0) in eV nm
MASS_OUTSIDE = 1.0      # assumed mass outside the dot; tested in analysis.py

# Band gap of the medium around the dot (eV): low, central and high values.
# Chosen before comparing with data and never fitted. See README.
MATRIX_GAPS = (5.0, 7.0, 9.0)

MODELS = {
    "brus": (False, False),
    "mass": (False, True),
    "walls": (True, False),
    "both": (True, True),
}


@dataclass(frozen=True)
class Material:
    name: str
    gap: float         # bulk band gap, eV
    m_electron: float  # free-electron masses
    m_hole: float      # free-electron masses
    epsilon: float     # relative permittivity


CDSE = Material("CdSe", gap=1.74, m_electron=0.13, m_hole=0.45, epsilon=9.6)
CDTE = Material("CdTe", gap=1.475, m_electron=0.096, m_hole=0.40, epsilon=10.4)


def barrier_height(material, matrix_gap):
    """Wall height, assuming the gap difference is shared equally."""
    return 0.5 * (matrix_gap - material.gap)


def attraction(diameter, material):
    """Electron-hole attraction energy (eV, positive number)."""
    return 1.786 * COULOMB / (material.epsilon * diameter / 2)


def confinement(radius, mass, barrier=None, mass_outside=MASS_OUTSIDE):
    """Confinement energy; barrier=None means infinite walls."""
    if barrier is None:
        return infinite_well(radius, mass)
    return finite_well(radius, mass, mass_outside, barrier)


def electron_energy(radius, material, barrier=None, varying_mass=False,
                    mass_outside=MASS_OUTSIDE):
    """Electron confinement energy.

    With varying_mass, m(E) = m (1 + E / Eg). E depends on m and m depends
    on E, so the two are iterated until they agree.
    """
    energy = confinement(radius, material.m_electron, barrier, mass_outside)
    if not varying_mass:
        return energy
    for _ in range(200):
        mass = material.m_electron * (1 + energy / material.gap)
        new_energy = confinement(radius, mass, barrier, mass_outside)
        if np.isnan(new_energy) or abs(new_energy - energy) < 1e-7:
            return new_energy
        energy = 0.5 * (energy + new_energy)
    raise RuntimeError("The mass iteration did not converge")


def absorption_energy(diameter, model, material=CDSE,
                      matrix_gap=MATRIX_GAPS[1], mass_outside=MASS_OUTSIDE):
    """Predicted first absorption energy (eV) for a diameter in nm."""
    finite_walls, varying_mass = MODELS[model]
    radius = diameter / 2
    barrier = barrier_height(material, matrix_gap) if finite_walls else None
    electron = electron_energy(radius, material, barrier, varying_mass, mass_outside)
    hole = confinement(radius, material.m_hole, barrier, mass_outside)
    return material.gap + electron + hole - attraction(diameter, material)
