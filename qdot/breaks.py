"""Milestone 5: change the structure of the model and see which conclusions survive.

Run python -m qdot.breaks. Rules and results are in docs/breaks.md.
"""

from concurrent.futures import ProcessPoolExecutor
from functools import partial

import numpy as np
import pandas as pd

from .compare import (NAMES, RESULTS, digest, effect_map, make_grid, scan, verdict)
from .inputs import load_constants, load_measurements, load_scenarios
from .levels import kane_mass


def fuller_rule(spin_orbit, coupling, mass, gap):
    """Mass law of Norris and Bawendi (1996), Eq. 3, with the mass at E = 0 kept."""
    return kane_mass(mass, gap, spin_orbit, coupling)


def variants(constants, dots):
    """name -> changes of the model: gap per dot, mass rule, models with a soft hole wall."""
    value, low = constants["value"], constants["low"]
    gap = np.full(len(dots), value["gap_wurtzite"])
    zincblende = (dots["structure"] == "zincblende").to_numpy()
    other_gap = np.where(zincblende, low["gap_zincblende"], gap)
    rule = partial(fuller_rule, value["split_off"], value["coupling"])
    walls = ("wall", "both")
    return {
        "reference": {"gap": gap},
        "fuller mass rule": {"gap": gap, "rule": rule},
        "soft hole wall, models with a finite wall": {"gap": gap, "soft_hole": walls},
        "soft hole wall, every model": {"gap": gap, "soft_hole": tuple(NAMES)},
        "zincblende gap 1.66 eV": {"gap": other_gap},
        "fuller rule, soft hole and 1.66 eV": {"gap": other_gap, "rule": rule, "soft_hole": walls},
    }


def judge(effects, table):
    """Each conclusion of milestone 4: a number, and whether it survives.

    effects: the verdict of question 1 for each parameter set.
    table: every combination, full electrostatics.
    """
    share = table["best"].value_counts(normalize=True)
    closer = table["closer"].value_counts(normalize=True)
    trend = digest(table).query("electrostatics == 'full'")["trend_pass"].max()
    singles = max(share.get("mass", 0), share.get("wall", 0))
    return {
        "1 walls remove more in all sets": (effects.count("wall"), effects.count("wall") == len(effects)),
        "2 simple is always too high": (table["signed_simple"].min(), table["signed_simple"].min() > 0),
        "3 no single repair is clearly best": (singles, singles == 0),
        "4 both is clearly best in most": (share.get("both", 0), share.get("both", 0) > 1 / 2),
        "5 wall closer than mass in most": (closer.get("wall", 0), closer.get("wall", 0) > 1 / 2),
        "6 no model passes the trend": (trend, trend == 0),
    }


def main():
    constants, dots, scenarios = load_constants(), load_measurements(), load_scenarios()
    value = constants["value"]
    sizes, energies = dots["diameter_nm"].to_numpy(), dots["energy_eV"].to_numpy()
    grid = make_grid(constants, value["electron_mass"])
    cases = variants(constants, dots)
    with ProcessPoolExecutor(4) as pool:
        # the slowest cases, with a soft hole wall, start first
        order = sorted(cases, key=lambda name: "soft_hole" not in cases[name])
        runs = {name: pool.submit(scan, sizes, energies, value["electron_mass"], cases[name]["gap"],
                                  grid, value["outside_permittivity"], cases[name].get("rule"),
                                  cases[name].get("soft_hole", ())) for name in order}
        tables = {name: runs[name].result() for name in cases}

    verdicts, digests, effects = [], [], []
    for name, change in cases.items():
        found = []
        for scenario, s in scenarios.iterrows():
            d = effect_map(sizes, s.electron_mass, change["gap"], [s.wall_height],
                           [s.outside_mass], change.get("rule"))[0, 0]
            found.append(verdict(d))
            effects.append([name, scenario, d.min(), d.max(), verdict(d)])
        part = digest(tables[name])
        part.insert(0, "case", name)
        digests.append(part)
        full = tables[name][tables[name]["full"]]
        full.attrs = tables[name].attrs
        for conclusion, (number, survives) in judge(found, full).items():
            verdicts.append([conclusion, name, number, "survives" if survives else "fails"])
    pd.DataFrame(effects, columns=["case", "set", "smallest", "largest", "verdict"]).to_csv(
        RESULTS / "m5_effect.csv", index=False, float_format="%.4f")
    pd.concat(digests).to_csv(RESULTS / "m5_summary.csv", index=False, float_format="%.4f")
    pd.DataFrame(verdicts, columns=["conclusion", "case", "number", "verdict"]).to_csv(
        RESULTS / "m5_verdicts.csv", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
