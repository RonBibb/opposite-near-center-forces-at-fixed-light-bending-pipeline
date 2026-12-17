"""Check saved force profiles against refinement and the Arb enclosures."""
import csv
import json
from pathlib import Path

from force import CASE_WALLS, total_weight, yukawa_force
import numpy as np
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent


def read_columns(filename):
    return np.genfromtxt(HERE / filename, names=True, delimiter=",")


def main():
    primary = read_columns("force.csv")
    comparison = read_columns("force_baseline.csv")
    certified = read_columns("force_bounds_refined.csv")
    if not (
        np.array_equal(primary["r_over_L"], comparison["r_over_L"])
        and np.array_equal(primary["r_over_L"], certified["r_over_L"])
    ):
        raise ArithmeticError("radius grids do not match")
    with (HERE / "modes.csv").open() as file:
        modes = list(csv.DictReader(file))
    target = 1 + sum(map(total_weight, ("tensor", "scalar"))) / 2
    refined_count = json.loads((HERE / "force_summary.json").read_text())["config"]["modes"]
    baseline_count = json.loads((HERE / "force_summary_baseline.json").read_text())["config"]["modes"]
    summary = {}
    for case in CASE_WALLS:
        field = f"{case}_force_over_Newton"
        ratios = primary[field]
        if np.any(np.diff(ratios) > 0):
            raise ArithmeticError(f"nonmonotone numerical force for the {case} wall")
        if np.any(ratios < certified[f"{case}_lower"]) or np.any(ratios > certified[f"{case}_upper"]):
            raise ArithmeticError(f"out-of-enclosure numerical force for the {case} wall")
        masses, weights = np.array([
            (float(row["mass_times_L"]), float(row["amplitude"]))
            for row in modes if row["wall_case"] == case
        ]).T

        def excess_from_half(r):
            return 1 + yukawa_force(masses * r) @ weights - target

        summary[case] = {
            "baseline_radial_modes_per_sector": baseline_count,
            "refined_radial_modes_per_sector": refined_count,
            "maximum_corrected_force_difference_between_truncations": float(
                np.max(abs(ratios - comparison[field]))
            ),
            "maximum_independent_fem_vs_continuous_shooting_difference": float(
                np.max(abs(primary[f"{case}_difference_from_fem"]))
            ),
            "r_over_L_at_50_percent_of_full_excess": brentq(excess_from_half, 2, 20),
            "all_sampled_radii_inside_arb_bounds": len(ratios),
        }
    (HERE / "verification.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
