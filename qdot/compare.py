"""Milestone 4: the fair comparison. Rules in docs/comparison.md.

Run python -m qdot.compare to write the tables in results/.
"""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from .electrostatics import attraction_factor, polarization
from .inputs import COULOMB, load_constants, load_measurements, load_scenarios
from .levels import NoBoundState, finite_wall_level, hard_wall_level
from .model import MODELS

TIE = 0.03            # eV, fixed in the plan
POWER_LIMIT = 0.2     # fixed in the plan
RESULTS = Path(__file__).parents[1] / "results"
NAMES = list(MODELS)


@dataclass(frozen=True)
class Grid:
    """The values that are varied together."""
    walls: np.ndarray
    outside_masses: np.ndarray
    hole_masses: np.ndarray
    permittivities: np.ndarray


def make_grid(constants, electron_mass, refine=1):
    """All four ranges with both ends included. refine=2 halves every step."""
    low, high = constants["low"], constants["high"]

    def steps(first, last, count, spacing=np.geomspace):
        return spacing(first, last, (count - 1) * refine + 1)

    # "same as inside" is the low end of the outside mass
    lowest_mass = min(low["outside_mass"], electron_mass)
    return Grid(
        steps(low["wall_height"], high["wall_height"], 13),
        steps(lowest_mass, high["outside_mass"], 9),
        steps(low["hole_mass"], high["hole_mass"], 7, np.linspace),
        steps(constants["value"]["permittivity_optical"],
              constants["value"]["permittivity_static"], 6, np.linspace))


def mass_rule(electron_mass, gap, rule):
    """Arguments (mass, gap) of the varying mass. rule(mass, gap) replaces Eq. 4 (milestone 5)."""
    return (electron_mass, gap) if rule is None else (rule(electron_mass, gap), None)


def electron_part(diameters, electron_mass, gap, wall, outside_mass, rule=None):
    """Electron energy and attraction factor, each with shape (model, dot).

    gap is one number, or one for each dot.

    The attraction factor does not depend on the hole mass, because a hard wall
    gives every mass the same wave. An electron that is not held gives nan.
    """
    energy, factor = np.empty((2, len(NAMES), len(diameters)))
    gaps = np.broadcast_to(gap, len(diameters))
    for m, (finite, varying) in enumerate(MODELS.values()):
        for d, diameter in enumerate(diameters):
            radius = diameter / 2
            mass, law_gap = (mass_rule(electron_mass, gaps[d], rule) if varying
                             else (electron_mass, None))
            try:
                if finite:
                    level = finite_wall_level(radius, mass, wall, outside_mass, law_gap)
                else:
                    level = hard_wall_level(radius, mass, law_gap)
            except NoBoundState:
                energy[m, d] = factor[m, d] = np.nan
                continue
            energy[m, d] = level.energy
            factor[m, d] = attraction_factor(level, hard_wall_level(radius, 1.0))
    return energy, factor


def totals(part, diameters, gap, hole_mass, permittivity, outside_permittivity, full):
    """Absorption energies in eV with shape (model, dot)."""
    energy, factor = part
    radii = np.asarray(diameters) / 2
    hole = np.array([hard_wall_level(r, hole_mass).energy for r in radii])
    total = gap + energy + hole
    if not full:
        # the simple model's electron has a hard wall and a constant mass
        return total - factor[NAMES.index("simple")] * COULOMB / (permittivity * radii)
    extra = [polarization(r, permittivity, outside_permittivity) for r in radii]
    return total - factor * COULOMB / (permittivity * radii) + extra


def power(diameters, energies, gap):
    """n in (E - gap) ~ 1 / D^n, from a straight line through the logarithms."""
    above = np.asarray(energies) - gap
    if np.any(above <= 0):
        return np.nan
    return -np.polyfit(np.log(diameters), np.log(above), 1)[0]


def effect_map(diameters, electron_mass, gap, walls, outside_masses, rule=None):
    """Question 1. Mass-only minus wall-only electron energy, in eV.

    Positive: the wall removes more. Shape (wall, outside mass, dot).
    """
    gaps = np.broadcast_to(gap, len(diameters))
    mass_only = np.array([hard_wall_level(d / 2, *mass_rule(electron_mass, g, rule)).energy
                          for d, g in zip(diameters, gaps)])
    out = np.empty((len(walls), len(outside_masses), len(diameters)))
    for i, wall in enumerate(walls):
        for j, outside_mass in enumerate(outside_masses):
            for n, diameter in enumerate(diameters):
                try:
                    level = finite_wall_level(diameter / 2, electron_mass, wall, outside_mass)
                    out[i, j, n] = mass_only[n] - level.energy
                except NoBoundState:
                    out[i, j, n] = np.nan
    return out


def verdict(difference, tie=TIE):
    """Wall or mass only if it holds for every dot, otherwise tie or mixed."""
    difference = np.asarray(difference)
    if np.isnan(difference).any():
        return "no bound state"
    if (difference >= tie).all():
        return "wall"
    if (difference <= -tie).all():
        return "mass"
    if (np.abs(difference) < tie).all():
        return "tie"
    return "mixed"


def best_model(average, tie=TIE):
    """The model with the smallest average error, if it wins by at least the tie."""
    if np.isnan(average).any():
        return "no bound state"
    order = np.argsort(average)
    if average[order[1]] - average[order[0]] < tie:
        return "tie"
    return NAMES[order[0]]


def closer_repair(average, tie=TIE):
    """Which single repair lies closer to the measurements: wall, mass or tie."""
    return verdict([average[NAMES.index("mass")] - average[NAMES.index("wall")]], tie)


def boundary(diameters, electron_mass, gap, outside_mass, target, pick, lowest,
             highest=1000):
    """Wall height at which pick (min or max) over the dots of the effect equals target.

    The effect of a wall only shrinks as the wall gets higher. Returns inf if
    target is not reached below the highest wall, nan if not above the lowest one.
    """
    def gap_to_target(wall):
        return pick(effect_map(diameters, electron_mass, gap, [wall], [outside_mass])) - target

    if gap_to_target(highest) > 0:
        return np.inf
    if gap_to_target(lowest) < 0:
        return np.nan
    return brentq(gap_to_target, lowest, highest)


def soft_hole_part(diameters, electron_mass, gap, wall, outside_mass, hole_mass, rule, models):
    """Hole energy and attraction factor when the hole has the electron's wall (milestone 5).

    Only the named models get the soft wall. Same shapes as electron_part.
    """
    energy, factor = np.empty((2, len(NAMES), len(diameters)))
    gaps = np.broadcast_to(gap, len(diameters))
    for m, (name, (finite, varying)) in enumerate(MODELS.items()):
        for d, diameter in enumerate(diameters):
            radius = diameter / 2
            mass, law_gap = (mass_rule(electron_mass, gaps[d], rule) if varying
                             else (electron_mass, None))
            try:
                electron = (finite_wall_level(radius, mass, wall, outside_mass, law_gap) if finite
                            else hard_wall_level(radius, mass, law_gap))
                hole = (finite_wall_level(radius, hole_mass, wall, outside_mass)
                        if name in models else hard_wall_level(radius, hole_mass))
            except NoBoundState:
                energy[m, d] = factor[m, d] = np.nan
                continue
            energy[m, d] = hole.energy
            factor[m, d] = attraction_factor(electron, hole)
    return energy, factor


def scan(diameters, energies, electron_mass, gap, grid, outside_permittivity,
         rule=None, soft_hole=()):
    """Questions 2 and 3 on every combination: one row each.

    rule and soft_hole change the model for milestone 5.
    """
    diameters, energies = np.asarray(diameters), np.asarray(energies)
    radii = diameters / 2
    measured = power(diameters, energies, gap)
    hole = np.array([[hard_wall_level(r, m).energy for r in radii] for m in grid.hole_masses])
    extra = np.array([[polarization(r, e, outside_permittivity) for r in radii]
                      for e in grid.permittivities])
    rows = []
    for wall in grid.walls:
        for outside_mass in grid.outside_masses:
            energy, factor = electron_part(diameters, electron_mass, gap, wall, outside_mass, rule)
            hard = factor[NAMES.index("simple")]
            for h, hole_mass in enumerate(grid.hole_masses):
                hole_energy = hole[h]
                if soft_hole:
                    hole_energy, factor = soft_hole_part(diameters, electron_mass, gap, wall,
                                                         outside_mass, hole_mass, rule, soft_hole)
                for p, permittivity in enumerate(grid.permittivities):
                    scale = COULOMB / (permittivity * radii)
                    base = gap + energy + hole_energy
                    for full in (False, True):
                        total = (base - factor * scale + extra[p] if full
                                 else base - hard * scale)
                        row = [wall, outside_mass, hole_mass, permittivity, full]
                        error = total - energies
                        above = total - gap
                        average = np.abs(error).mean(axis=1)
                        slope = (np.full(4, np.nan) if np.isnan(total).any() or (above <= 0).any()
                                 else -np.polyfit(np.log(diameters), np.log(above).T, 1)[0])
                        rows.append(row + [*average, *error.mean(axis=1), *slope,
                                           best_model(average), closer_repair(average)])
    columns = (["wall", "outside_mass", "hole_mass", "permittivity", "full"]
               + [f"{kind}_{name}" for kind in ("average", "signed", "power") for name in NAMES]
               + ["best", "closer"])
    table = pd.DataFrame(rows, columns=columns)
    table.attrs["measured_power"] = measured
    return table


def digest(table):
    """Best-model shares, ranges and trend passes, for common and full runs."""
    rows = []
    measured = table.attrs["measured_power"]
    for full, part in table.groupby("full"):
        for name in NAMES:
            average, signed = part[f"average_{name}"], part[f"signed_{name}"]
            slope = part[f"power_{name}"]
            rows.append({
                "electrostatics": "full" if full else "common", "model": name,
                "clearly_best": (part["best"] == name).mean(),
                "tie": (part["best"] == "tie").mean(),
                "wall_closer_than_mass": (part["closer"] == "wall").mean(),
                "mass_closer_than_wall": (part["closer"] == "mass").mean(),
                "average_low": average.min(), "average_middle": average.median(),
                "average_high": average.max(),
                "signed_low": signed.min(), "signed_high": signed.max(),
                "power_low": slope.min(), "power_high": slope.max(), "power_measured": measured,
                "trend_pass": (abs(slope - measured) <= POWER_LIMIT).mean(),
                "no_result": average.isna().mean(), "combinations": len(part)})
    return pd.DataFrame(rows)


def size_sets(dots):
    """Every choice of dots and sizes: name -> (diameters, energies)."""
    both = dots[dots["tem_diameter_nm"].notna()]
    single = dots[dots["double_peak"] == "no"]
    ms, energy = "diameter_nm", "energy_eV"
    sets = {
        "mass spectrometry, 9 dots": (dots[ms], dots[energy]),
        "mass spectrometry, 8 dots": (both[ms], both[energy]),
        "microscope, 8 dots": (both["tem_diameter_nm"], both[energy]),
        "without double peaks, 6 dots": (single[ms], single[energy]),
    }
    # the average distance between the two methods, tried in both directions
    shift = (both[ms] - both["tem_diameter_nm"]).mean()
    ratio = (both["tem_diameter_nm"] / both[ms]).mean()
    sets[f"all sizes {shift:.2f} nm smaller"] = (dots[ms] - shift, dots[energy])
    sets[f"all sizes {shift:.2f} nm larger"] = (dots[ms] + shift, dots[energy])
    sets[f"all sizes {1 - ratio:.0%} smaller"] = (dots[ms] * ratio, dots[energy])
    sets[f"all sizes {1 - ratio:.0%} larger"] = (dots[ms] * (2 - ratio), dots[energy])
    for structure, group in dots.groupby("structure"):
        sets[f"{structure} only, {len(group)} dots"] = (group[ms], group[energy])
    return {name: (d.to_numpy(), e.to_numpy()) for name, (d, e) in sets.items()}


def random_sizes(dots, settings, draws=2000, seed=0):
    """Give every dot its own random size error, with the printed spread as its width.

    settings: electron_mass, gap, wall, outside_mass, hole_mass, permittivity,
    outside_permittivity. Returns the average error of each draw (draw, model) and
    the measured and model powers of each draw.
    """
    s = dict(settings)
    size = dots["diameter_nm"].to_numpy()
    energy = dots["energy_eV"].to_numpy()
    normal = np.random.default_rng(seed).standard_normal((draws, len(size)))
    drawn = size + normal * dots["diameter_error_nm"].to_numpy()
    fine = np.linspace(drawn.min(), drawn.max(), 200)
    part = electron_part(fine, s["electron_mass"], s["gap"], s["wall"], s["outside_mass"])
    curve = totals(part, fine, s["gap"], s["hole_mass"], s["permittivity"],
                   s["outside_permittivity"], True)
    predicted = np.stack([np.interp(drawn, fine, line) for line in curve], axis=1)
    average = np.abs(predicted - energy).mean(axis=2)
    powers = np.array([[power(d, energy, s["gap"])] + [power(d, line, s["gap"]) for line in lines]
                       for d, lines in zip(drawn, predicted)])
    return average, powers


def main():
    RESULTS.mkdir(exist_ok=True)
    constants, dots, scenarios = load_constants(), load_measurements(), load_scenarios()
    value, low, high = constants["value"], constants["low"], constants["high"]
    gap, outside = value["gap_wurtzite"], value["outside_permittivity"]
    sizes = dots["diameter_nm"].to_numpy()

    # Question 1
    rows = []
    for name, s in scenarios.iterrows():
        d = effect_map(sizes, s.electron_mass, gap, [s.wall_height], [s.outside_mass])[0, 0]
        row = {"set": name, "smallest": d.min(), "largest": d.max(), "verdict": verdict(d)}
        # with full electrostatics the wall also weakens the attraction
        _, factor = electron_part(sizes, s.electron_mass, gap, s.wall_height, s.outside_mass)
        lost = (factor[NAMES.index("mass")] - factor[NAMES.index("wall")]) * COULOMB / (sizes / 2)
        for key in ("permittivity_static", "permittivity_optical"):
            net = d - lost / value[key]
            row |= {f"net_smallest_{value[key]}": net.min(), f"net_largest_{value[key]}": net.max(),
                    f"net_verdict_{value[key]}": verdict(net)}
        rows.append(row)
    pd.DataFrame(rows).to_csv(RESULTS / "q1_sets.csv", index=False)
    walls = np.geomspace(low["wall_height"], 60, 81)
    rows = []
    for mass in (value["electron_mass"], low["electron_mass"]):
        masses = np.geomspace(min(low["outside_mass"], mass), high["outside_mass"], 41)
        table = effect_map(sizes, mass, gap, walls, masses)
        for i, wall in enumerate(walls):
            for j, outside_mass in enumerate(masses):
                d = table[i, j]
                rows.append([mass, wall, outside_mass, d.min(), d.max(), verdict(d)])
    pd.DataFrame(rows, columns=["electron_mass", "wall", "outside_mass", "smallest", "largest",
                                "verdict"]).to_csv(RESULTS / "q1_map.csv", index=False)

    rows = []
    for mass in (value["electron_mass"], low["electron_mass"]):
        for outside_mass in (mass, 0.2, 0.3, 0.5, high["outside_mass"]):
            at = (sizes, mass, gap, outside_mass)
            start = low["wall_height"]
            rows.append([mass, outside_mass, boundary(*at, TIE, np.min, start),
                         boundary(*at, 0.0, np.min, start), boundary(*at, 0.0, np.max, start),
                         boundary(*at, -TIE, np.max, start)])
    pd.DataFrame(rows, columns=["electron_mass", "outside_mass", "wall_wins_below",
                                "equal_first_dot", "equal_last_dot", "mass_wins_above"]
                 ).to_csv(RESULTS / "q1_boundaries.csv", index=False, float_format="%.3f")

    # Questions 2 and 3. Every case is independent, so they run side by side.
    energy = dots["energy_eV"].to_numpy()
    mass = value["electron_mass"]
    grid = make_grid(constants, mass)
    cases = {name: (d, e, mass, gap, grid, outside) for name, (d, e) in size_sets(dots).items()}
    light = low["electron_mass"]
    cases["electron mass 0.11"] = (sizes, energy, light, gap, make_grid(constants, light), outside)
    cases["gap 1.76 eV"] = (sizes, energy, mass, high["gap_wurtzite"], grid, outside)
    for e in (low["outside_permittivity"], high["outside_permittivity"]):
        cases[f"outside permittivity {e:g}"] = (sizes, energy, mass, gap, grid, e)
    cases["finer grid"] = (sizes, energy, mass, gap, make_grid(constants, mass, 2), outside)
    with ProcessPoolExecutor(4) as pool:
        # the slowest case first
        runs = {name: pool.submit(scan, *cases[name]) for name in reversed(cases)}
        tables = {name: runs[name].result() for name in cases}
    tables["mass spectrometry, 9 dots"].to_csv(RESULTS / "q2_all_combinations.csv",
                                               index=False, float_format="%.5f")
    digests = []
    for name, table in tables.items():
        part = digest(table)
        part.insert(0, "case", name)
        digests.append(part)
    pd.concat(digests).to_csv(RESULTS / "q2_q3_summary.csv", index=False, float_format="%.4f")

    # The three complete sets
    rows = []
    for name, s in scenarios.iterrows():
        part = electron_part(sizes, s.electron_mass, gap, s.wall_height, s.outside_mass)
        for permittivity in (value["permittivity_static"], value["permittivity_optical"]):
            for full in (False, True):
                total = totals(part, sizes, gap, value["hole_mass"], permittivity, outside, full)
                for m, model in enumerate(NAMES):
                    error = total[m] - energy
                    rows.append([name, permittivity, "full" if full else "common", model,
                                 np.abs(error).mean(), error.mean(),
                                 power(sizes, total[m], gap), power(sizes, energy, gap), *error])
    pd.DataFrame(rows, columns=["set", "permittivity", "electrostatics", "model", "average",
                                "signed", "power", "power_measured",
                                *(f"error_dot{i}" for i in range(1, len(sizes) + 1))]
                 ).to_csv(RESULTS / "q2_sets.csv", index=False, float_format="%.4f")

    # Separate size errors
    rows = []
    for name, s in scenarios.iterrows():
        average, powers = random_sizes(dots, dict(
            electron_mass=s.electron_mass, gap=gap, wall=s.wall_height,
            outside_mass=s.outside_mass, hole_mass=value["hole_mass"],
            permittivity=value["permittivity_static"], outside_permittivity=outside))
        best = np.array([best_model(a) for a in average])
        held = np.isfinite(powers).all(axis=1)
        for m, model in enumerate(NAMES):
            rows.append([name, model, (best == model).mean(), (best == "tie").mean(),
                         (best == "no bound state").mean(),
                         *np.nanpercentile(average[:, m], [5, 50, 95]),
                         *np.percentile(powers[:, 0], [5, 50, 95]),
                         (abs(powers[held, m + 1] - powers[held, 0]) <= POWER_LIMIT).mean()])
    pd.DataFrame(rows, columns=["set", "model", "clearly_best", "tie", "no_bound_state", "average_p5",
                                "average_p50", "average_p95", "power_measured_p5",
                                "power_measured_p50", "power_measured_p95", "trend_pass"]
                 ).to_csv(RESULTS / "random_sizes.csv", index=False, float_format="%.4f")


if __name__ == "__main__":
    main()
