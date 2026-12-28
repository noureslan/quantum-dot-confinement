"""Print the reference comparison: python -m qdot"""

from .inputs import load_constants, load_measurements
from .model import MODELS, Settings, errors, summarize


def reference_settings(constants, permittivity):
    value = constants["value"]
    return Settings(
        gap=value["gap_wurtzite"], electron_mass=value["electron_mass"],
        hole_mass=value["hole_mass"], permittivity=value[permittivity],
        wall_height=value["wall_height"], outside_mass=value["outside_mass"],
        outside_permittivity=value["outside_permittivity"])


def main():
    constants, dots = load_constants(), load_measurements()
    print("Nine dots, mass-spectrometry sizes. One set of constants, not a conclusion.")
    print("Average error / average signed error (eV)")
    for permittivity in ("permittivity_static", "permittivity_optical"):
        settings = reference_settings(constants, permittivity)
        for full in (False, True):
            print(f"\n{permittivity}, {'full' if full else 'common'} electrostatics")
            for model in MODELS:
                e = errors(dots["diameter_nm"], dots["energy_eV"], model, settings, full)
                average, signed = summarize(e)
                print(f"  {model:7s} {average:.3f} / {signed:+.3f}")


if __name__ == "__main__":
    main()
