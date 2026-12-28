"""The model of Norris and Bawendi (1996), rebuilt with their own equations.

Phys. Rev. B 53, 16338, all on p. 16342. This is not our model: they use another
gap, another electron mass and the three-band hole. It is here to test our code.
"""

from functools import lru_cache

from hole_in_3d import lowest_levels
from qdot.inputs import COULOMB, KINETIC
from qdot.levels import finite_wall_level, hard_wall_level, kane_mass

GAP = 1.839            # eV, at 10 K
ELECTRON_MASS = 0.11
COUPLING = 17.5        # their Ep, eV
SPIN_ORBIT = 0.42      # eV
GAMMA1, GAMMA = 2.04, 0.58
WALL = 8.9             # eV, their fit
OUTSIDE_MASS = 1.0     # free electron in the solvent
ATTRACTION = 1.8       # as they print it

PERMITTIVITY = 9.7     # not stated by them; Wang and Zunger (1996), p. 9581


@lru_cache
def three_band_hole(radius):
    unit = KINETIC / radius**2
    return unit * lowest_levels(GAMMA1, GAMMA, 6, split_off=SPIN_ORBIT / unit)[0]


def norris_energy(radius, permittivity=PERMITTIVITY, outside_mass=OUTSIDE_MASS,
                  constant_mass=False, hole_mass=None):
    """Energy of their first excited state. The options make the wrong versions."""
    mass = ELECTRON_MASS if constant_mass else kane_mass(ELECTRON_MASS, GAP, SPIN_ORBIT, COUPLING)
    electron = finite_wall_level(radius, mass, WALL, outside_mass).energy
    hole = three_band_hole(radius) if hole_mass is None else hard_wall_level(radius, hole_mass).energy
    return GAP + electron + hole - ATTRACTION * COULOMB / (permittivity * radius)
