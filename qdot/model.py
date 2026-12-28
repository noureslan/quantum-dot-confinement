"""The four models and their comparison with measured dots."""

from dataclasses import dataclass, fields

import numpy as np

from .electrostatics import attraction, polarization
from .levels import finite_wall_level, hard_wall_level

# name: (finite electron wall, varying electron mass)
MODELS = {
    "simple": (False, False),
    "mass": (False, True),
    "wall": (True, False),
    "both": (True, True),
}


@dataclass(frozen=True)
class Settings:
    """Every number a prediction needs. There are no defaults on purpose."""
    gap: float
    electron_mass: float
    hole_mass: float
    permittivity: float
    wall_height: float
    outside_mass: float
    outside_permittivity: float

    def __post_init__(self):
        for field in fields(self):
            value = getattr(self, field.name)
            if not (np.isfinite(value) and value > 0):
                raise ValueError(f"{field.name} must be a positive number, got {value}")


@dataclass(frozen=True)
class Prediction:
    """Absorption energy in eV, split into its parts."""
    gap: float
    electron: float
    hole: float
    attraction: float
    polarization: float

    @property
    def total(self):
        return self.gap + self.electron + self.hole - self.attraction + self.polarization


def predict(diameter, model, settings, full_electrostatics):
    """Predict one dot. Raises NoBoundState if the electron is not held.

    full_electrostatics=False: every model gets the hard-wall attraction and no
    polarization, so the models differ only in the electron level.
    full_electrostatics=True: the attraction follows the leaking electron, and
    the polarization term is added.
    """
    finite, varying = MODELS[model]
    radius = diameter / 2
    gap = settings.gap if varying else None
    hard = hard_wall_level(radius, settings.electron_mass)
    if finite:
        electron = finite_wall_level(radius, settings.electron_mass, settings.wall_height,
                                     settings.outside_mass, gap)
    else:
        electron = hard_wall_level(radius, settings.electron_mass, gap)
    hole = hard_wall_level(radius, settings.hole_mass)

    cloud = electron if full_electrostatics else hard
    extra = 0.0
    if full_electrostatics:
        extra = polarization(radius, settings.permittivity, settings.outside_permittivity)
    return Prediction(settings.gap, electron.energy, hole.energy,
                      attraction(cloud, hole, settings.permittivity), extra)


def errors(diameters, energies, model, settings, full_electrostatics):
    """Prediction minus measurement, one value per dot, in eV."""
    predicted = [predict(d, model, settings, full_electrostatics).total for d in diameters]
    return np.array(predicted) - np.asarray(energies)


def summarize(values):
    """Average size of the errors, and average with their signs, in eV."""
    values = np.asarray(values)
    return np.abs(values).mean(), values.mean()
