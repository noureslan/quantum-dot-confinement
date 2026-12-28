"""Load constants, published parameter sets and measured dots from data/."""

from pathlib import Path

import pandas as pd
from scipy import constants as si

DATA = Path(__file__).parents[1] / "data"

NM = si.nano
KINETIC = si.hbar**2 / (2 * si.m_e) / si.e / NM**2           # hbar^2 / 2 m0, eV nm^2
COULOMB = si.e / (4 * si.pi * si.epsilon_0) / NM             # e^2 / 4 pi eps0, eV nm


def load_constants():
    """Material constants, one row per key: value, range, label and source."""
    return pd.read_csv(DATA / "constants.csv", index_col="key")


def load_scenarios():
    """Complete parameter sets, each kept as its source uses it."""
    return pd.read_csv(DATA / "scenarios.csv", index_col="name")


def load_measurements():
    """Nine measured batches. The smallest one has no microscope size."""
    return pd.read_csv(DATA / "measurements.csv")
