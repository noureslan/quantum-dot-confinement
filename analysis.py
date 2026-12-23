"""Compare the models with experiment. Run: python analysis.py

Writes the figures to figures/ and the numbers to results/.
"""

from dataclasses import replace
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from models import CDSE, CDTE, MATRIX_GAPS, MODELS, absorption_energy
from reference import load_measurements, reference_energy

ROOT = Path(__file__).parent
FIGURES = ROOT / "figures"
RESULTS = ROOT / "results"

TOLERANCE = 0.1                       # eV, fixed before any comparison
DIAMETERS = np.linspace(2.0, 8.0, 61)  # nm
LABELS = {
    "brus": "1. Brus (infinite walls)",
    "mass": "2. Varying mass only",
    "walls": "3. Finite walls only",
    "both": "4. Both",
}
COLORS = dict(zip(MODELS, ["#257de0", "#f47230", "#00b894", "#6a4ce2"]))
STYLES = dict(zip(MODELS, ["-", "--", "-", "--"]))
INK, MUTED, GRID = "#191919", "#666666", "#e7e7e7"

plt.rcParams.update({
    "font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": MUTED, "axes.labelcolor": MUTED, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": MUTED, "axes.grid": True,
    "grid.color": GRID, "axes.axisbelow": True, "lines.linewidth": 2,
    "legend.frameon": False, "axes.titlelocation": "left",
})


def predict(model, diameters=DIAMETERS, **options):
    return np.array([absorption_energy(d, model, **options) for d in diameters])


def save(fig, name):
    fig.tight_layout()
    fig.savefig(FIGURES / name, dpi=200)
    plt.close(fig)


def smallest_valid_diameter(error, diameters=DIAMETERS):
    """Smallest diameter from which the error stays within tolerance."""
    outside = np.flatnonzero(np.abs(error) > TOLERANCE)
    if len(outside) == 0:
        return diameters[0]
    if outside[-1] == len(diameters) - 1:
        return np.nan
    return diameters[outside[-1] + 1]


def plot_energy(predictions, yu, jasieniak, data):
    fig, ax = plt.subplots(figsize=(7.5, 5))
    for model, energy in predictions.items():
        ax.plot(DIAMETERS, energy, STYLES[model], color=COLORS[model], label=LABELS[model])
    ax.plot(DIAMETERS, yu, color=INK, label="Yu 2003 (fit to data)")
    ax.plot(DIAMETERS, jasieniak, ":", color=INK, label="Jasieniak 2009 (fit to data)")
    ax.errorbar(data["diameter_nm"], data["energy_eV"], xerr=data["diameter_error_nm"],
                fmt="o", ms=6, color=INK, mec="white", elinewidth=1, zorder=5,
                label="Tiwari 2026 (mass spectrometry size)")
    ax.plot(data["tem_diameter_nm"], data["energy_eV"], "o", ms=6, mfc="white", color=INK,
            zorder=5, label="Tiwari 2026 (TEM size)")
    ax.set(xlabel="Diameter (nm)", ylabel="First absorption energy (eV)", ylim=(1.7, 4),
           title="Finite walls remove most of the simple model's error (CdSe)")
    ax.legend(fontsize=9)
    save(fig, "energy_vs_diameter.png")


def plot_error(predictions, yu, jasieniak):
    low, _, high = (predict("walls", matrix_gap=gap) - yu for gap in MATRIX_GAPS)
    fig, ax = plt.subplots(figsize=(7.5, 5))
    ax.axhspan(-TOLERANCE, TOLERANCE, color=GRID, label="±0.1 eV tolerance")
    ax.fill_between(DIAMETERS, low, high, color=COLORS["walls"], alpha=0.25, lw=0,
                    label="Finite walls: range of wall heights")
    for model, energy in predictions.items():
        ax.plot(DIAMETERS, energy - yu, STYLES[model], color=COLORS[model], label=LABELS[model])
    ax.plot(DIAMETERS, jasieniak - yu, ":", color=INK, label="Jasieniak 2009 minus Yu 2003")
    ax.set(xlabel="Diameter (nm)", ylabel="Model minus Yu 2003 (eV)", ylim=(-0.3, 1),
           title="Where each model leaves the 0.1 eV band (CdSe)")
    ax.legend(fontsize=9)
    save(fig, "error_vs_diameter.png")


def plot_effects(predictions):
    brus = predictions["brus"]
    drops = {
        "walls": ("Finite walls alone", brus - predictions["walls"]),
        "mass": ("Varying mass alone", brus - predictions["mass"]),
        "both": ("Both together", brus - predictions["both"]),
    }
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    for model, (label, drop) in drops.items():
        ax.plot(DIAMETERS, drop, STYLES[model], color=COLORS[model], label=label)
    ax.set(xlabel="Diameter (nm)", ylabel="Energy removed from Brus model (eV)", ylim=(0, None),
           title="The two effects overlap: together they are less than their sum")
    ax.legend()
    save(fig, "effect_sizes.png")


def plot_outside_mass(yu):
    masses = {"0.25": 0.25, "0.5": 0.5, "1 (main result)": 1.0, "2": 2.0}
    blues = ["#9cc7f5", "#5fa3ea", "#257de0", "#0f4687"]
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    ax.axhspan(-TOLERANCE, TOLERANCE, color=GRID, label="±0.1 eV tolerance")
    for (label, mass), color in zip(masses.items(), blues):
        ax.plot(DIAMETERS, predict("walls", mass_outside=mass) - yu, color=color,
                label=f"Outside mass = {label}")
    ax.set(xlabel="Diameter (nm)", ylabel="Finite-wall model minus Yu 2003 (eV)",
           title="The agreement depends on the mass assumed outside the dot (CdSe)")
    ax.legend(fontsize=9)
    save(fig, "outside_mass.png")


def plot_cdte():
    diameters = np.linspace(3.0, 7.0, 41)
    yu = reference_energy(diameters, "Yu CdTe")
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    ax.axhspan(-TOLERANCE, TOLERANCE, color=GRID, label="±0.1 eV tolerance")
    for model in MODELS:
        error = predict(model, diameters, material=CDTE) - yu
        ax.plot(diameters, error, STYLES[model], color=COLORS[model], label=LABELS[model])
    ax.set(xlabel="Diameter (nm)", ylabel="Model minus Yu 2003 (eV)", ylim=(-0.4, 1.2),
           title="The same choices do not carry over fully to CdTe")
    ax.legend(fontsize=9)
    save(fig, "cdte_test.png")
    return diameters, yu


def main():
    FIGURES.mkdir(exist_ok=True)
    RESULTS.mkdir(exist_ok=True)

    predictions = {model: predict(model) for model in MODELS}
    yu = reference_energy(DIAMETERS, "Yu CdSe")
    jasieniak = reference_energy(DIAMETERS, "Jasieniak CdSe")
    data = load_measurements()

    plot_energy(predictions, yu, jasieniak, data)
    plot_error(predictions, yu, jasieniak)
    plot_effects(predictions)
    plot_outside_mass(yu)
    cdte_diameters, cdte_yu = plot_cdte()

    tem = data.dropna(subset="tem_diameter_nm")
    heavy_hole = replace(CDSE, m_hole=0.9)

    rows = []
    for model in MODELS:
        at_data = predict(model, data["diameter_nm"]) - data["energy_eV"]
        at_tem = predict(model, tem["tem_diameter_nm"]) - tem["energy_eV"]
        heavy = predict(model, data["diameter_nm"], material=heavy_hole) - data["energy_eV"]
        cdte = predict(model, cdte_diameters, material=CDTE) - cdte_yu
        rows.append({
            "model": LABELS[model],
            "MAE_measured_eV": np.abs(at_data).mean(),
            "bias_measured_eV": at_data.mean(),
            "MAE_measured_TEM_size_eV": np.abs(at_tem).mean(),
            "MAE_measured_hole_0.9_eV": np.abs(heavy).mean(),
            "MAE_Yu_eV": np.abs(predictions[model] - yu).mean(),
            "within_0.1eV_from_nm": smallest_valid_diameter(predictions[model] - yu),
            "MAE_CdTe_eV": np.abs(cdte).mean(),
        })
    summary = pd.DataFrame(rows)
    summary.to_csv(RESULTS / "summary.csv", index=False, float_format="%.3f")

    table = pd.DataFrame({"diameter_nm": DIAMETERS, **predictions,
                          "yu_2003": yu, "jasieniak_2009": jasieniak})
    table.to_csv(RESULTS / "cdse_energies.csv", index=False, float_format="%.4f")

    print(summary.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
