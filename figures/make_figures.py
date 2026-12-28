"""Draw the figures of docs/report.md.

Run: python figures/make_figures.py
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).parents[1]
sys.path.insert(0, str(ROOT))

from qdot.compare import power
from qdot.inputs import load_constants, load_measurements, load_scenarios
from qdot.levels import finite_wall_level, hard_wall_level

RESULTS, FIGURES = ROOT / "results", ROOT / "figures"
INK, SOFT, GRID, BLUE, GREY = "#191919", "#555555", "#e4e4e4", "#257de0", "#8a8a8a"
MODELS = {"simple": "Simple", "mass": "Growing mass", "wall": "Finite wall", "both": "Both corrections"}
ELECTRON_MASS = 0.13

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 11, "text.color": INK, "axes.labelcolor": SOFT,
    "xtick.color": SOFT, "ytick.color": SOFT, "axes.edgecolor": GREY, "axes.spines.top": False,
    "axes.spines.right": False, "axes.titlelocation": "left", "axes.titlesize": 13,
    "axes.axisbelow": True, "grid.color": GRID, "savefig.dpi": 200})


def save(figure, name):
    figure.savefig(FIGURES / name, bbox_inches="tight", facecolor="white")
    plt.close(figure)


def effect():
    """Figure 1: which correction removes more energy, for an electron mass of 0.13."""
    table = pd.read_csv(RESULTS / "q1_boundaries.csv")
    table = table[table["electron_mass"] == ELECTRON_MASS]
    figure, axis = plt.subplots(figsize=(8, 5))
    x = np.linspace(ELECTRON_MASS, 1, 200)  # straight lines between the saved outside masses
    low, high = (np.interp(x, table["outside_mass"], table[c]) for c in ("wall_wins_below", "mass_wins_above"))
    axis.fill_between(x, 0.4, low, color=BLUE, alpha=0.18, linewidth=0)
    axis.fill_between(x, high, 150, color=GREY, alpha=0.25, linewidth=0)
    axis.plot(x, low, color=BLUE, linewidth=2)
    axis.plot(x, high, color=GREY, linewidth=2)
    axis.text(0.45, 2.6, "Finite wall removes more,\nall nine batches")
    axis.text(0.16, 75, "Growing mass removes more,\nall nine batches")
    axis.text(0.50, 21, "Depends on the batch, or a tie")
    labels = {"norris": "Norris and Bawendi*", "laheld": "Laheld and Einevoll", "version2": "My own set"}
    for name, row in load_scenarios().iterrows():
        axis.plot(row["outside_mass"], row["wall_height"], "o", color=INK, markersize=8,
                  markeredgecolor="white", clip_on=False, zorder=3)
        left = row["outside_mass"] < 0.5
        axis.annotate(labels[name], (row["outside_mass"], row["wall_height"]),
                      (10 if left else -10, 0), textcoords="offset points",
                      ha="left" if left else "right", va="center")
    axis.set(yscale="log", xlim=(0.13, 1), ylim=(0.4, 150),
             xlabel="Mass outside the dot (free electron = 1)", ylabel="Wall height (eV), logarithmic scale",
             title="Figure 1. Which correction removes more energy")
    axis.set_yticks([0.5, 1, 2, 5, 10, 20, 50, 100], ["0.5", "1", "2", "5", "10", "20", "50", "100"])
    axis.minorticks_off()
    axis.set_xticks([0.13, 0.3, 0.5, 0.7, 1], ["0.13", "0.3", "0.5", "0.7", "1"])
    figure.text(0.08, -0.03, "Electron mass 0.13.   * This set uses 0.11.", color=SOFT, fontsize=9)
    save(figure, "figure1_effect.png")


def error():
    """Figure 2: predicted minus measured energy, constants of Norris and Bawendi."""
    table = pd.read_csv(RESULTS / "q2_sets.csv")
    table = table[(table["set"] == "norris") & (table["permittivity"] == 9.7)
                  & (table["electrostatics"] == "full")].set_index("model")
    sizes = load_measurements()["diameter_nm"]
    figure, axis = plt.subplots(figsize=(8, 5))
    style = {"simple": ("s", "white"), "mass": ("^", "white"), "wall": ("D", GREY), "both": ("o", BLUE)}
    for model, label in MODELS.items():
        errors = table.loc[model, [f"error_dot{i + 1}" for i in range(len(sizes))]].astype(float)
        marker, fill = style[model]
        axis.plot(sizes, errors, marker, color=BLUE if model == "both" else "#666666",
                  markerfacecolor=fill, markersize=8)
        first = sizes.argmin()
        axis.annotate(label, (sizes[first], errors.iloc[first]), (-10, 0),
                      textcoords="offset points", ha="right", va="center")
    axis.axhline(0, color=INK, linewidth=1)
    axis.text(5.25, -0.03, "0 = agrees with the measurement", ha="right", va="top", color=SOFT, fontsize=9)
    axis.grid(axis="y")
    axis.set(xlim=(1.85, 5.25), ylim=(-0.12, 1.6), xlabel="Dot diameter (nm)",
             ylabel="Predicted minus measured energy (eV)", title="Figure 2. Error of each model against size")
    axis.set_xticks([3, 3.5, 4, 4.5, 5])
    save(figure, "figure2_error.png")


def trend():
    """Figure 3: the power n, measured and in the models."""
    gap = load_constants().loc["gap_wurtzite", "value"]
    first, blind = load_measurements(), pd.read_csv(ROOT / "data" / "blind_measurements.csv")
    groups = {"First nine batches": first, "All 14 batches": pd.concat([first, blind]),
              "Three new batches": blind[blind["unseen"] == "yes"]}
    summary = pd.read_csv(RESULTS / "q2_q3_summary.csv")
    summary = summary[(summary["case"] == "mass spectrometry, 9 dots")
                      & (summary["electrostatics"] == "full")].set_index("model")
    figure, axis = plt.subplots(figsize=(8, 4.4))
    names, places = [], []
    for i, (name, dots) in enumerate(groups.items()):
        n = power(dots["diameter_nm"].to_numpy(), dots["energy_eV"].to_numpy(), gap)
        axis.plot(n, -i, "o", color=BLUE, markersize=9)
        axis.text(n + 0.03, -i, f"{n:.2f}", va="center", color=SOFT)
        names.append(name), places.append(-i)
    for i, (model, label) in enumerate(MODELS.items()):
        low, high = summary.loc[model, ["power_low", "power_high"]]
        axis.barh(-4 - i, high - low, left=low, height=0.45, color=GREY)
        axis.text(high + 0.03, -4 - i, f"{low:.2f} to {high:.2f}", va="center", color=SOFT)
        names.append(label), places.append(-4 - i)
    axis.text(0.95, 0.75, "Measured", color=SOFT, fontsize=10)
    axis.text(0.95, -3.25, "Models, all 4,914 combinations", color=SOFT, fontsize=10)
    axis.set_yticks(places, names)
    axis.tick_params(axis="y", length=0, labelcolor=INK)
    axis.spines["left"].set_visible(False)
    axis.grid(axis="x")
    axis.set(xlim=(0.95, 2.6), ylim=(-7.6, 1.2), xticks=[1, 1.5, 2, 2.5], xlabel="Power n (a larger n means a steeper fall)",
             title="Figure 3. How steeply the energy falls with size")
    save(figure, "figure3_trend.png")


def wave():
    """The electron wave in a 3 nm dot, my own set of constants."""
    row, radius = load_scenarios().loc["version2"], 1.5
    r = np.linspace(1e-6, 3, 601)
    inside = r <= radius
    hard = hard_wall_level(radius, row["electron_mass"])
    soft = finite_wall_level(radius, row["electron_mass"], row["wall_height"], row["outside_mass"])
    figure, axis = plt.subplots(figsize=(8, 4.4))
    axis.axvspan(radius, 3, color=GREY, alpha=0.12, linewidth=0)
    for level, label, color, style in ((hard, "Infinite wall", "#666666", "--"), (soft, "Finite wall", BLUE, "-")):
        edge = np.sin(level.k * radius) / (level.k * radius)
        tail = np.zeros_like(r) if np.isinf(level.q) else edge * radius / r * np.exp(-level.q * (r - radius))
        axis.plot(r, np.where(inside, np.sin(level.k * r) / (level.k * r), tail), style, color=color,
                  linewidth=2, label=f"{label}, {level.energy:.2f} eV")
    axis.text(1.45, 1.03, "Inside the dot", ha="right", color=SOFT, fontsize=10)
    axis.text(1.55, 1.03, "Outside the dot", color=SOFT, fontsize=10)
    axis.legend(frameon=False, loc="center right")
    axis.set(xlim=(0, 3), ylim=(0, 1.1), xlabel="Distance from the centre (nm)",
             ylabel="Wave, set to 1 at the centre", title="Electron wave in a 3 nm dot")
    save(figure, "wave.png")


if __name__ == "__main__":
    effect()
    error()
    trend()
    wave()
