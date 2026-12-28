from dataclasses import replace

import numpy as np
import pytest

from qdot.__main__ import main, reference_settings
from qdot.inputs import load_constants, load_measurements
from qdot.levels import NoBoundState
from qdot.model import MODELS, Settings, errors, predict, summarize

# The settings used by the three reviewers of the plan.
REVIEW = Settings(gap=1.74, electron_mass=0.13, hole_mass=0.53, permittivity=9.6,
                  wall_height=2.63, outside_mass=1.0, outside_permittivity=2.0)


def mean_errors(settings, full=False):
    dots = load_measurements()
    result = {}
    for model in MODELS:
        e = errors(dots["diameter_nm"], dots["energy_eV"], model, settings, full)
        result[model] = (np.abs(e).mean(), e.mean())
    return result


@pytest.mark.parametrize("model, energy", [("simple", 3.518), ("wall", 2.456),
                                           ("mass", 2.937), ("both", 2.422)])
def test_smallest_dot_against_the_second_review(model, energy):
    assert predict(2.7, model, REVIEW, False).total == pytest.approx(energy, abs=6e-4)


@pytest.mark.parametrize("model, average, signed", [
    ("simple", 0.4472, 0.4472), ("wall", 0.0653, -0.0551),
    ("mass", 0.2126, 0.2126), ("both", 0.0781, -0.0755)])
def test_nine_dots_against_the_second_review(model, average, signed):
    assert mean_errors(REVIEW)[model] == pytest.approx((average, signed), abs=2e-4)


@pytest.mark.parametrize("hole_mass, wall, mass", [
    (0.45, 0.0446, 0.2495), (0.63, 0.0880, 0.1796), (1.14, 0.1662, 0.1070)])
def test_hole_mass_changes_the_best_fit(hole_mass, wall, mass):
    result = mean_errors(replace(REVIEW, hole_mass=hole_mass))
    assert result["wall"][0] == pytest.approx(wall, abs=2e-4)
    assert result["mass"][0] == pytest.approx(mass, abs=2e-4)


def test_hole_and_permittivity_cancel_in_the_effect_size():
    def difference(settings):
        return (predict(3.4, "mass", settings, False).total
                - predict(3.4, "wall", settings, False).total)

    changed = replace(REVIEW, hole_mass=1.14, permittivity=6.2, outside_permittivity=1.0)
    assert difference(changed) == pytest.approx(difference(REVIEW), abs=1e-12)


def test_repairs_lower_the_energy_and_overlap():
    e = {m: predict(3.0, m, REVIEW, False).total for m in MODELS}
    assert e["both"] < e["wall"] < e["simple"]
    assert e["both"] < e["mass"] < e["simple"]
    assert e["simple"] - e["both"] < (e["simple"] - e["wall"]) + (e["simple"] - e["mass"])


def test_diameter_is_not_the_radius():
    p = predict(4.0, "simple", REVIEW, False)
    assert p.electron == pytest.approx(0.723135, abs=1e-6)  # R = 2 nm
    assert p.hole == pytest.approx(0.177373, abs=1e-6)


def test_full_electrostatics_changes_only_two_terms():
    common, full = (predict(3.0, "both", REVIEW, f) for f in (False, True))
    assert (common.gap, common.electron, common.hole) == (full.gap, full.electron, full.hole)
    assert common.polarization == 0 < full.polarization
    assert full.attraction < common.attraction


def test_full_electrostatics_size():
    # Two calculations found 0.05 to 0.10 eV for the leaking electron at 9.6
    dots = load_measurements()["diameter_nm"]
    shift = [predict(d, "wall", REVIEW, True).total - predict(d, "wall", REVIEW, False).total
             for d in dots]
    assert (min(shift), max(shift)) == pytest.approx((0.047, 0.100), abs=1e-3)


@pytest.mark.parametrize("model", MODELS)
def test_large_dot_tends_to_the_gap(model):
    assert predict(400.0, model, REVIEW, True).total == pytest.approx(1.74, abs=2e-3)


def test_unbound_electron_is_reported():
    shallow = replace(REVIEW, wall_height=0.05)
    with pytest.raises(NoBoundState):
        errors([2.7], [2.41], "wall", shallow, False)


@pytest.mark.parametrize("name", Settings.__dataclass_fields__)
def test_impossible_settings_are_refused(name):
    with pytest.raises(ValueError):
        replace(REVIEW, **{name: -1.0})


def test_summary_does_not_let_errors_cancel():
    assert summarize([0.3, -0.1]) == pytest.approx((0.2, 0.1))


def test_printed_table_equals_the_calculation(capsys):
    main()
    printed = [line.split() for line in capsys.readouterr().out.splitlines() if " / " in line][1:]
    expected = []
    for permittivity in ("permittivity_static", "permittivity_optical"):
        settings = reference_settings(load_constants(), permittivity)
        for full in (False, True):
            for model, (average, signed) in mean_errors(settings, full).items():
                expected.append([model, f"{average:.3f}", "/", f"{signed:+.3f}"])
    assert printed == expected
