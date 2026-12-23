"""Published experimental references. Sources are listed in data/SOURCES.md."""

from pathlib import Path

import numpy as np
import pandas as pd

HC = 1239.84  # eV nm
DATA_FILE = Path(__file__).parent / "data" / "measurements.csv"

# Coefficients from the highest power of wavelength (nm) to the constant.
SIZING_CURVES = {
    "Yu CdSe": (1.6122e-9, -2.6575e-6, 1.6242e-3, -0.4277, 41.57),
    "Jasieniak CdSe": (1.62974e-9, -2.85743e-6, 1.8873e-3, -0.54736, 59.60816),
    "Yu CdTe": (9.8127e-7, -1.7147e-3, 1.0064, -194.84),
}

# Wavelength windows (nm) in which each curve rises steadily.
WINDOWS = {
    "Yu CdSe": (430, 670),
    "Jasieniak CdSe": (430, 670),
    "Yu CdTe": (480, 740),
}


def sizing_diameter(wavelength, curve):
    """Diameter (nm) for a first absorption peak (nm)."""
    return np.polyval(SIZING_CURVES[curve], wavelength)


def reference_energy(diameter, curve):
    """Absorption energy (eV) for a diameter, by inverting a sizing curve."""
    wavelength = np.linspace(*WINDOWS[curve], 5000)
    size = sizing_diameter(wavelength, curve)
    if np.any(np.diff(size) <= 0):
        raise ValueError(f"{curve} does not rise steadily in its window")
    if np.any(np.asarray(diameter) < size[0]) or np.any(np.asarray(diameter) > size[-1]):
        raise ValueError(f"Diameter outside the window of {curve}")
    return HC / np.interp(diameter, size, wavelength)


def load_measurements():
    """Measured dots, one per row. One of them has no TEM diameter."""
    return pd.read_csv(DATA_FILE)
