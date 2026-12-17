#!/usr/bin/env python3
"""Validate signs, exact beta coverage and reproducibility of the force receipt."""

import argparse
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def finite_ordered(bounds):
    lower, upper = map(Decimal, (bounds["lower"], bounds["upper"]))
    require(lower.is_finite() and upper.is_finite() and lower <= upper, "force bounds")
    return lower, upper


def correct_sign(bounds, sign):
    lower, upper = finite_ordered(bounds)
    return lower > 0 if sign > 0 else upper < 0


def record_beta(record):
    return tuple(map(Fraction, record["beta"]))


def validate(path, require_cover):
    record = json.loads(path.read_text())
    source = record["sha256"]
    require(
        set(source) == {"certify_beta_brackets.py", "certify.py", "inherited_convex_stiffness.py"},
        "implementation source set",
    )
    for name, expected in source.items():
        actual = sha256((path.parent / name).read_bytes()).hexdigest()
        require(actual == expected, f"source hash {name}")
    require(record["radius_order"] == [0, 4], "ordered radii")
    params = record["parameters"]
    require(
        (params["X"], params["epsilon"], params["D0_and_D1"], params["a0_and_a1"]) ==
        ("1.4107196860610394", "0.01", "3", "1"), "fixed model",
    )
    require(params["beta0_and_beta1"] == "common beta in [10, 100]", "equal beta inputs")
    require(params["positive_bare_curvatures"], "strictly convex bare potentials")
    for name in ("n0_n1_at_beta_10", "n0_n1_at_beta_100"):
        require(all(correct_sign(value, 1) for value in params[name]), "positive normalization")
    domain = (Fraction(10), Fraction(100))
    brackets = tuple(record_beta(record["brackets"][str(radius)]) for radius in (0, 4))
    (c_left, c_right), (r_left, r_right) = brackets
    require(domain[0] < c_left < c_right < r_left < r_right < domain[1], "disjoint brackets")
    require(all(hi - lo <= 1 for lo, hi in brackets), "bracket widths")
    for i, radius in enumerate((0, 4)):
        bracket = record["brackets"][str(radius)]
        require(bracket["strict_negative_to_positive"], f"R={radius} crossing")
        for beta, field, sign in zip(
            brackets[i], ("lower_endpoint_force", "upper_endpoint_force"), (-1, 1),
        ):
            point = record["reported_point_witnesses"][str(beta)]
            require(record_beta(point) == (beta, beta), f"R={radius} beta={beta} anchor")
            require(point["force"][i] == bracket[field], f"R={radius} beta={beta} enclosure")
            require(correct_sign(bracket[field], sign), f"R={radius} beta={beta} sign")
        if not require_cover:
            continue
        for left, right, label, sign in (
            (domain[0], brackets[i][0], "inward", -1),
            (brackets[i][1], domain[1], "outward", 1),
        ):
            cover = record["beta_exterior_coverage"][str(radius)][label]
            require(not cover["unresolved"], f"R={radius} {label} boxes all resolved")
            for box in sorted(cover["certified"], key=record_beta):
                start, end = record_beta(box)
                require(start == left < end, f"R={radius} {label} contiguous coverage")
                require(correct_sign(box["force"][i], sign), f"R={radius} {label} box sign")
                left = end
            require(left == right, f"R={radius} {label} right boundary")
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--replay", type=Path)
    parser.add_argument("--point-only", action="store_true")
    args = parser.parse_args()
    original = validate(args.receipt, not args.point_only)
    print("Strict opposite endpoint signs and disjoint brackets of width at most one verified.")
    if not args.point_only:
        print("All exterior beta signs verified, including the other force's sign at each bracket.")
    if args.replay:
        replay = validate(args.replay, not args.point_only)
        del original["runtime"], replay["runtime"]
        require(original == replay, "exact replay of scientific fields")
        print("All scientific fields match the fresh replay.")


if __name__ == "__main__":
    main()
