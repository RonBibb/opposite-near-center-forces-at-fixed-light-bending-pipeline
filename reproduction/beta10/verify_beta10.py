#!/usr/bin/env python3
"""Check certificate provenance, required signs, and an optional replay."""
import argparse
from decimal import Decimal
import hashlib
import json
from pathlib import Path


FILES = ("certify_beta10.py", "certify.py", "inherited_convex_stiffness.py")
SCALAR_CASES = (
    "D0=3,D1=1/12", "D0=3,D1=3", "D0=D1=2.440", "D0=3,D1=inf", "D0=D1=inf",
)
EXPECTED_AT_CENTER = set(SCALAR_CASES)
EXPECTED_AT_FOUR = set(SCALAR_CASES[:2])


def enclosure(entry):
    lower, upper = Decimal(entry["lower"]), Decimal(entry["upper"])
    if not lower.is_finite() or not upper.is_finite() or lower > upper:
        raise ValueError(f"invalid interval {entry}")
    return lower, upper


def verify(result):
    expected_inputs = ("10", "1.4107196860610394", "0.01")
    keys = ("beta0_and_beta1", "X", "epsilon")
    if tuple(result[key] for key in keys) != expected_inputs:
        raise ValueError("incorrect model inputs")
    directory = Path(__file__).resolve().parent
    for name in FILES:
        if hashlib.sha256((directory / name).read_bytes()).hexdigest() != result["sha256"][name]:
            raise ValueError(f"hash mismatch for {name}")
    data = result["results_by_radius"]
    if set(data) != {"0", "4"} or set(data["0"]) != EXPECTED_AT_CENTER or set(data["4"]) != EXPECTED_AT_FOUR:
        raise ValueError("incorrect radii or stiffness coverage")
    for radius, rows in data.items():
        for name, record in rows.items():
            difference_upper = enclosure(record["scalar_minus_6s_tensor"])[1]
            force_upper = enclosure(record["outward_acceleration_per_energy_per_radius"])[1]
            if difference_upper >= 0 or force_upper >= 0 or record["direction"] != "inward":
                raise ValueError(f"unresolved or wrong sign at R={radius}, {name}")

    at_center = data["0"]
    tensor = enclosure(result["tensor_moments_by_radius"]["0"]["tensor_force_moment_times_6s"])
    diagonal = enclosure(at_center["D0=D1=2.440"]["scalar_force_moment"])
    saturation = enclosure(at_center["D0=D1=inf"]["scalar_force_moment"])
    if not diagonal[1] < saturation[0] < saturation[1] < tensor[0]:
        raise ValueError("unresolved central scalar-vs-tensor ordering")
    if not all(enclosure(value)[0] > 0 for value in result["bare_curvatures_for_examples"].values()):
        raise ValueError("example bare curvatures must be strictly positive")
    if enclosure(result["inward_lensing_slope_per_energy"])[0] <= 0:
        raise ValueError("unresolved positive lensing slope")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--replay", type=Path)
    args = parser.parse_args()
    result = json.loads(args.receipt.read_text())
    verify(result)
    if args.replay:
        replay = json.loads(args.replay.read_text())
        verify(replay)
        result.pop("runtime")
        replay.pop("runtime")
        if result != replay:
            raise ValueError("replay scientific fields differ")
    print("Verified required signed intervals, code hashes, and scalar-to-tensor ordering.")
    if args.replay:
        print("Replay matched every scientific field.")


if __name__ == "__main__":
    main()
