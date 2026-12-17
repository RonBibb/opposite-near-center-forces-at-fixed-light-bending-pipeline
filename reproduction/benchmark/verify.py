#!/usr/bin/env python3
"""Check the saved slab coverage and contract the first-root bracket exactly."""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path


def endpoints(data):
    lower, upper = Fraction(data["lower"]), Fraction(data["upper"])
    if lower > upper:
        raise ValueError("unordered interval")
    return lower, upper


def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def verify_slabs(slabs, begin, end, label):
    cursor = begin
    for slab in slabs:
        left, right = map(Fraction, slab["radius"])
        require(left == cursor and right > left, f"gap or inverted radius in {label}")
        cursor = right
    require(cursor == end, f"{label} ends at the wrong radius")


def reach(start, segments, amount, use_upper, step_sign):
    """Invert the integral of a piecewise constant derivative envelope."""
    position = start
    for width, lower, upper in segments:
        speed = upper if use_upper else lower
        if amount <= width * speed:
            return position + step_sign * (amount / speed)
        amount -= width * speed
        position += step_sign * width
    return position


def outward_decimal(value, lower):
    scale = 10**6
    quotient, remainder = divmod(value.numerator * scale, value.denominator)
    if lower and remainder == 0:
        quotient -= 1
    if not lower:
        quotient += 1
    return f"{quotient // scale}.{quotient % scale:06d}"


def contract(data):
    near = data["near_zero"]
    zero, start = map(Fraction, near["radius"])
    require(zero == 0 < start, "near-zero slab must start at zero")
    require(endpoints(near["soft"])[1] < 0 < endpoints(near["hard"])[0],
            "near-zero sign check failed")
    root = data["first_root_bracket"]
    left, right = map(Fraction, root["radius"])
    require(start < left < right, "invalid root endpoints")
    verify_slabs(data["radius_slabs"], start, left, "force slabs")
    for slab in data["radius_slabs"]:
        require(endpoints(slab["soft"])[1] < 0 < endpoints(slab["hard"])[0],
                "force slab sign check failed")
    require(endpoints(root["soft_throughout"])[1] < 0, "soft branch is not signed on root slab")
    left_min, left_max = endpoints(root["hard_left"])
    right_min, right_max = endpoints(root["hard_right"])
    require(right_min <= right_max < 0 < left_min <= left_max, "root endpoint signs fail")

    derivative_slabs = root["hard_derivative_slabs"]
    verify_slabs(derivative_slabs, left, right, "derivative slabs")
    global_lo, global_hi = endpoints(root["hard_derivative_throughout"])
    segments = []
    for slab in derivative_slabs:
        lo, hi = endpoints(slab["derivative"])
        require(global_lo <= lo <= hi <= global_hi < 0, "derivative slab sign check failed")
        a, b = map(Fraction, slab["radius"])
        segments.append((b - a, -hi, -lo))

    left_approach = (
        reach(left, segments, left_min, True, 1),
        reach(left, segments, left_max, False, 1),
    )
    backwards = list(reversed(segments))
    right_approach = (
        reach(right, backwards, -right_min, False, -1),
        reach(right, backwards, -right_max, True, -1),
    )
    lower = max(left, left_approach[0], right_approach[0])
    upper = min(right, left_approach[1], right_approach[1])
    require(left <= lower < upper <= right, "root contraction must be nonempty and nested")
    a, b = outward_decimal(lower, True), outward_decimal(upper, False)
    require(Fraction(a) < lower < upper < Fraction(b), "reported decimal bracket must be open")
    return {
        "strict_unique_first_hard_root_bracket": [a, b],
        "strict_opposite_accelerations_for": f"0 < R <= {a}",
        "soft_inward_through_R": str(right),
        "method": "integration of exact rational endpoints of Arb-enclosed derivative slabs",
        "checked_force_slabs_excluding_analytic_near_zero": len(data["radius_slabs"]),
        "checked_derivative_slabs_in_root_bracket": len(derivative_slabs),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("--replay", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = json.loads(args.receipt.read_text())
    for name, expected in data["sha256"].items():
        actual = hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
        require(actual == expected, f"hash mismatch: {name}")
    if args.replay:
        replay = json.loads(args.replay.read_text())
        scientific = {name for name in data if name != "runtime"}
        require(set(data) == set(replay), "replay result fields differ")
        require(all(data[name] == replay[name] for name in scientific), "replay scientific fields differ")
    serialized = json.dumps(contract(data), indent=2) + "\n"
    if args.output:
        with args.output.open("x") as output:
            output.write(serialized)
    print(serialized, end="")


if __name__ == "__main__":
    main()
