#!/usr/bin/env python3
"""Check saved outward intervals, source bindings, diagnostic and optional full replay."""

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(path):
    return json.loads(path.read_text(), parse_float=Fraction)


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def interval(bounds):
    lo, hi = Fraction(bounds["lower"]), Fraction(bounds["upper"])
    require(lo <= hi, "reversed interval")
    return lo, hi


def contains(bounds, value):
    lo, hi = interval(bounds)
    return lo <= value <= hi


def verification(certificate, preflight, diagnostic, replay):
    inputs = read(HERE / "inputs.json")
    require(certificate["input_sha256"] == sha(HERE / "inputs.json"), "inputs changed")
    require(certificate["scope_sha256"] == sha(HERE / "SCOPE.md"), "frozen scope changed")
    script_paths = ["certify_second_warp.py", "upstream/certify.py",
                    "upstream/inherited_convex_stiffness.py"]
    require(set(certificate["scripts_sha256"]) == set(script_paths), "code bindings incomplete")
    for path in script_paths:
        require(certificate["scripts_sha256"][path] == sha(HERE / path), f"code changed: {path}")
    require(certificate["parameters"] == inputs["selected_background"] |
            {"stiffnesses": inputs["stiffnesses"], "radius": inputs["radius"]},
            "certificate parameters differ from the freeze")
    settings = certificate["settings"]
    for key, value in inputs["meshes"][settings["stage"] - 1].items():
        require(settings[key] == value, f"mesh changed: {key}")
    grid = settings["momentum_grid"]
    require(grid[0][0] == "0.005" and grid[-1][1] == "160", "tail cutoffs changed")
    for low, high, count in grid:
        require(0 < Fraction(low) < Fraction(high) and count > 0, "invalid momentum block")
    require(all(left[1] == right[0] for left, right in zip(grid, grid[1:])),
            "momentum blocks do not cover consecutively")
    require(settings["momentum_nodes"] == 1 + sum(count for _, _, count in grid),
            "wrong number of momentum nodes")
    require(preflight == certificate["admissibility"], "preflight and certificate differ")
    require(all(interval(x)[0] > 0 for x in (*preflight["n"], *preflight["kappa"], preflight["s"])),
            "endpoint positivity failed")
    require(all(interval(x)[1] < 0 for x in preflight["rejected_epsilon_n"]),
            "discarded epsilon did not fail both endpoint checks")

    directions = {}
    radius = Fraction(inputs["radius"])
    tensor_range = interval(certificate["common_tensor_F"])
    for case, row in certificate["case_results"].items():
        case_bounds = preflight["stiffness_cases"][case]
        require(all(interval(x)[0] > 0 for x in (*case_bounds["bare_wall_curvatures"], *case_bounds["rho"])),
                f"wall positivity failed: {case}")
        lo, hi = interval(row["F"])
        alo, ahi = interval(row["a_per_E"])
        slo, shi = interval(row["scalar_F"])
        require(alo <= radius * hi and radius * lo <= ahi, f"inconsistent acceleration scale: {case}")
        require(lo <= tensor_range[1] + shi and tensor_range[0] + slo <= hi,
                f"inconsistent component sum: {case}")
        directions[case] = "outward" if lo > 0 else ("inward" if hi < 0 else "unresolved")
        require(directions[case] == row["direction"], f"force direction mismatches its interval: {case}")
    resolved = set(directions.values())
    disposition = "inconclusive" if "unresolved" in resolved else (
        "certified_opposite_signs" if len(resolved) == 2 else "certified_same_sign")
    require(certificate["disposition"] == disposition, "wrong terminal classification")
    require(len(diagnostic["meshes"]) == len(inputs["diagnostic_meshes"]), "missing independent mesh")
    for observed, frozen in zip(diagnostic["meshes"], inputs["diagnostic_meshes"]):
        for key, value in frozen.items():
            require(observed[key] == value, f"independent mesh changed: {key}")
        for key in ("common_tensor_F", "common_tensor_moment"):
            require(contains(certificate[key], observed[key]), f"independent tensor check failed: {key}")
        for case, values in observed["case_results"].items():
            for key in ("scalar_moment", "scalar_F", "F", "a_per_E"):
                require(contains(certificate["case_results"][case][key], values[key]),
                        f"independent scalar or force check failed: {case} {key}")
    if replay is not None:
        science = {key: value for key, value in certificate.items() if key != "runtime"}
        replay_science = {key: value for key, value in replay.items() if key != "runtime"}
        require(science == replay_science, "full replay changed at least one scientific field")

    return {
        "disposition": disposition,
        "directions": directions,
        "checked_two_independent_meshes": True,
        "replayed_all_scientific_fields_and_node_hash": replay is not None,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificate", type=Path, default=HERE / "certified.json")
    parser.add_argument("--preflight", type=Path, default=HERE / "admissibility.json")
    parser.add_argument("--diagnostic", type=Path, default=HERE / "diagnostic.json")
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    result = verification(read(args.certificate), read(args.preflight), read(args.diagnostic),
                          read(args.replay) if args.replay else None)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
