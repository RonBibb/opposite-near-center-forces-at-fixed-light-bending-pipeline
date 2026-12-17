#!/usr/bin/env python3
"""Enclose Paper G's force and deflection moments using its original variables.

Run with Python 3 and python-flint 0.9.0. See the accompanying README for the reproduction command
and the manuscript for the mathematical enclosure. All classified signs use interval endpoints.
"""

import argparse
import concurrent.futures
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
import hashlib
import json
import math
import multiprocessing
import os
from pathlib import Path
import platform
import time

import flint
from flint import arb, ctx


PRECISION = 120
ctx.prec = PRECISION
X_TEXT = "1.4107196860610394"
X = arb(X_TEXT)
CONVEXITY_THRESHOLD = 2 * Fraction(X_TEXT)
EPS = arb("0.01")
BETA = arb(100)
AMAX = (EPS / 12).exp()
E2 = (-2 * X).exp()
N_LEFT = 1 - (2 * X - 1 + E2) / 6
N_RIGHT = (5 + (2 * X + 1) * E2) / 6
S = N_LEFT * N_RIGHT
SPRINGS = (2 * BETA / (3 * N_LEFT), 2 * BETA / (3 * N_RIGHT))
SCALAR_WEIGHTS = (1 / (X**2 * EPS), 1 / (X**2 * EPS * E2))
BASE_D = ["0.5", "1", "2", "3", "5", "10", "20", "30", "50", "100"]
GRID = [
    ("0.005", "0.1", 190),
    ("0.1", "1", 450),
    ("1", "4", 750),
    ("4", "12", 800),
    ("12", "32", 400),
    ("32", "160", 256),
]


def number(value):
    return arb(value.numerator) / value.denominator


def panel_coefficients(cells):
    """Point lower and upper bounds on (inverse principal, q, spectral weight)."""
    table = [[], []]
    for index in range(cells):
        left, right = arb(index) / cells, arb(index + 1) / cells
        y = left.union(right)
        decay = (-2 * X * y).exp()
        a = (EPS * (1 - decay - y * (1 - E2)) / 12).exp()
        derivative_squared = X**2 * EPS * decay
        channels = (
            (1 / a**4, arb(0), a**2),
            (a**2 * derivative_squared, 2 / (3 * a**2), 1 / (a**4 * derivative_squared)),
        )
        for destination, channel in zip(table, channels):
            lower = tuple(coefficient.lower() for coefficient in channel)
            upper = tuple(coefficient.upper() for coefficient in channel)
            if not (lower[0] > 0 and lower[1] >= 0 and lower[2] > 0):
                raise ArithmeticError("cooperative panel condition failed")
            destination.append((lower, upper))
    return table


def constant_matrix(coefficients, k2, width):
    alpha, q, w = coefficients
    gamma = q + k2 * w
    rate = (alpha * gamma).sqrt()
    positive_exp = (rate * width).exp()
    negative_exp = 1 / positive_exp
    diagonal = (positive_exp + negative_exp) / 2
    off_diagonal_factor = (positive_exp - negative_exp) / (2 * rate)
    return diagonal, alpha * off_diagonal_factor, gamma * off_diagonal_factor


def multiply_left(matrix, product):
    diagonal, m01, m10 = matrix
    p00, p01, p10, p11 = product
    return (
        diagonal * p00 + m01 * p10,
        diagonal * p01 + m01 * p11,
        m10 * p00 + diagonal * p10,
        m10 * p01 + diagonal * p11,
    )


def positive_transfer(panel, k2, width):
    lower = (arb(1), arb(0), arb(0), arb(1))
    upper = lower
    for lower_coefficients, upper_coefficients in panel:
        lower = multiply_left(constant_matrix(lower_coefficients, k2, width), lower)
        upper = multiply_left(constant_matrix(upper_coefficients, k2, width), upper)
    return tuple((a.lower(), b.upper()) for a, b in zip(lower, upper))


def serialized(interval_pair):
    return tuple(tuple(int(entry) for entry in endpoint.man_exp()) for endpoint in interval_pair)


def transfer_block(assignment):
    points, cells = assignment
    tensor_panels, scalar_panels = panel_coefficients(cells)
    width = arb(1) / cells
    rows = []
    for point in points:
        k2 = number(point)**2
        t00, t01, t10, t11 = positive_transfer(tensor_panels, k2, width)
        boundary = BETA * k2
        tensor_denom = [
            t10[index] + boundary * (t11[index] + t00[index] + boundary * t01[index])
            for index in range(2)
        ]
        s00, s01, s10, s11 = positive_transfer(scalar_panels, k2, width)
        mass_left, mass_right = (2 * k2 * w for w in SCALAR_WEIGHTS)
        k_left, k_right = SPRINGS
        # Coefficients of 1/R_D as a polynomial in 1/D.
        scalar_denoms = [
            [
                s10[index] + k_left * s11[index] + k_right * s00[index]
                + k_left * k_right * s01[index],
                mass_left * s11[index] + mass_right * s00[index]
                + (k_left * mass_right + k_right * mass_left) * s01[index],
                mass_left * mass_right * s01[index],
            ]
            for index in range(2)
        ]
        if not all(c > 0 for c in tensor_denom + scalar_denoms[0] + scalar_denoms[1]):
            raise ArithmeticError("nonpositive transfer denominator coefficient")
        tensor = ((1 / tensor_denom[1]).lower(), (1 / tensor_denom[0]).upper())
        scalar = [(lo.lower(), hi.upper()) for lo, hi in zip(*scalar_denoms)]
        rows.append((serialized(tensor), [serialized(pair) for pair in scalar]))
    return rows


def momentum_grid(subdivision):
    points = []
    grid = []
    for left, right, count in GRID:
        count *= subdivision
        a, b = Fraction(left), Fraction(right)
        step = (b - a) / count
        points.extend(a + index * step for index in range(count))
        grid.append([left, right, count])
    points.append(b)
    return points, grid


def moment_weights(points, power):
    values = [point**(power + 1) / (power + 1) for point in points]
    return [number(right - left) for left, right in zip(values[:-1], values[1:])]


def ultraviolet_bound(hi, power, scalar):
    """Integrate the global constant comparison bound above the momentum cut."""
    if scalar:
        g_min = 1 / (AMAX**4 * X**2 * EPS)
        f_min = X**2 * EPS * E2
    else:
        g_min = arb(1)
        f_min = 1 / AMAX**4
    c = (g_min * f_min).sqrt()
    n = power - 1
    integral = sum(
        arb(math.factorial(n) // math.factorial(n - index)) * hi**(n - index) / c**(index + 1)
        for index in range(n + 1)
    )
    return 2 * c * (-c * hi).exp() * integral / (g_min * (1 - (-2 * c * hi).exp()))


def moment(responses, weights, infrared, ultraviolet):
    """Use exact monomial panel integrals and monotonicity of the resolvent."""
    lower, upper = arb(0), arb(0)
    for left, right, weight in zip(responses[:-1], responses[1:], weights):
        lower += weight * right[0]
        upper += weight * left[1]
    return lower.lower(), (upper + infrared + ultraviolet).upper()


def arb_hull(interval_pair):
    return interval_pair[0].union(interval_pair[1])


def decimal_bound(endpoint, lower):
    """Round the exact dyadic Arb endpoint outward to 23 decimal digits."""
    mantissa, exponent = (int(item) for item in endpoint.man_exp())
    with localcontext() as context:
        context.prec = 23
        context.rounding = ROUND_FLOOR if lower else ROUND_CEILING
        if exponent >= 0:
            return str(+Decimal(mantissa * 2**exponent))
        return str(Decimal(mantissa * 5**(-exponent)).scaleb(exponent))


def bounds(interval_pair):
    return dict(zip(("lower", "upper"), (
        decimal_bound(interval_pair[0], True),
        decimal_bound(interval_pair[1], False),
    )))


def bounds_arb(value):
    return bounds((value.lower(), value.upper()))


def text_fraction(value):
    integer, remainder = divmod(value.numerator, value.denominator)
    digits = []
    while remainder:
        if len(digits) > 24:
            raise ValueError("stiffness is not a short terminating decimal")
        digit, remainder = divmod(10 * remainder, value.denominator)
        digits.append(str(digit))
    return str(integer) + ("." + "".join(digits) if digits else "")


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def benchmark_check(path, tensor_moment, lens_moment, control_point):
    """Compare the new enclosures at D=100 with the frozen benchmark receipt."""
    original = json.loads(path.read_text())
    pairs = {
        "tensor_force": (bounds(tensor_moment), original["moments"]["tensor_force"]["interval"]),
        "scalar_force": (control_point["scalar_force_moment"], original["moments"]["scalar_force"]["interval"]),
        "central_acceleration": (
            control_point["outward_acceleration_per_energy_per_radius"],
            original["outward_acceleration_per_energy_per_radius"],
        ),
        "central_inward_lensing": (
            bounds_arb(arb_hull(lens_moment) / (4 * arb.pi())),
            original["inward_lensing_slope_per_energy"],
        ),
    }
    checks = {}
    for label, (new, old) in pairs.items():
        old_lower, old_upper = map(Decimal, old[1:-1].split(","))
        checks[label] = (
            old_lower < Decimal(new["lower"]) <= Decimal(new["upper"]) < old_upper
        )
    return checks


def calculate(args):
    start = time.monotonic()
    points, grid = momentum_grid(args.subdivision)
    block_size = math.ceil(len(points) / args.workers)
    assignments = [
        (points[index:index + block_size], args.y_cells)
        for index in range(0, len(points), block_size)
    ]
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=args.workers, mp_context=multiprocessing.get_context("fork")
    ) as pool:
        transfers = [point for block in pool.map(transfer_block, assignments) for point in block]
    print(f"Computed {len(transfers)} pairs of transfer enclosures", flush=True)

    start_k, end_k = number(points[0]), number(points[-1])
    scalar_zero_bound = 3 * S / (2 * (1 + 2 * BETA))
    if not (N_LEFT > 0 and N_RIGHT > 0 and scalar_zero_bound < arb(1) / 200):
        raise ArithmeticError("normalization or scalar infrared bound failed")
    scalar_ir = scalar_zero_bound * start_k**3 / 3
    tensor_ir = start_k**3 / (6 * BETA)
    lens_ir = start_k**2 / (4 * BETA)
    scalar_uv = ultraviolet_bound(end_k, 2, True)
    tensor_uv = ultraviolet_bound(end_k, 4, False)
    lens_uv = ultraviolet_bound(end_k, 3, False)
    tensor_responses = [tuple(map(arb, row[0])) for row in transfers]
    scalar_coefficients = [list(zip(*(tuple(map(arb, pair)) for pair in row[1]))) for row in transfers]
    tensor = moment(tensor_responses, moment_weights(points, 4), tensor_ir, tensor_uv)
    lens = moment(tensor_responses, moment_weights(points, 3), lens_ir, lens_uv)
    scalar_weights = moment_weights(points, 2)
    target = 6 * S * arb_hull(tensor)
    observed = {}

    def evaluate(stiffness):
        if stiffness in observed:
            return
        d = number(stiffness)
        inverse = 1 / d
        scalar_responses = []
        for (a_lo, b_lo, c_lo), (a_hi, b_hi, c_hi) in scalar_coefficients:
            lo = 1 / (a_hi + inverse * (b_hi + inverse * c_hi))
            hi = 1 / (a_lo + inverse * (b_lo + inverse * c_lo))
            scalar_responses.append((lo.lower(), hi.upper()))
        scalar = moment(scalar_responses, scalar_weights, scalar_ir, scalar_uv)
        difference = target - arb_hull(scalar)
        acceleration = -difference / (54 * arb.pi()**2 * S)
        curvature_left, curvature_right = d - 2 * X, d + 2 * X
        # The decimal threshold and X are exact frozen rational inputs.
        left_sign = (stiffness > CONVEXITY_THRESHOLD) - (stiffness < CONVEXITY_THRESHOLD)
        if left_sign > 0 and not curvature_left > 0:
            raise ArithmeticError("left bare curvature comparison failed")
        if left_sign < 0 and not curvature_left < 0:
            raise ArithmeticError("left bare curvature comparison failed")
        if left_sign == 0 and not curvature_left.contains(0):
            raise ArithmeticError("left bare curvature at the exact threshold must contain zero")
        if not curvature_right > 0:
            raise ArithmeticError("right bare curvature comparison failed")
        if difference > 0:
            direction = "inward"
        elif difference < 0:
            direction = "outward"
        else:
            direction = "unresolved"
        observed[stiffness] = {
            "D": text_fraction(stiffness),
            "direction": direction,
            "left_curvature_sign": left_sign,
            "strictly_positive_bare_curvatures": left_sign == 1,
            "bare_left_curvature": bounds_arb(curvature_left),
            "bare_right_curvature": bounds_arb(curvature_right),
            "scalar_force_moment": bounds(scalar),
            "central_force_difference": bounds_arb(difference),
            "outward_acceleration_per_energy_per_radius": bounds_arb(acceleration),
        }

    def signs():
        return (
            max(stiffness for stiffness in observed if observed[stiffness]["direction"] == "inward"),
            min(stiffness for stiffness in observed if observed[stiffness]["direction"] == "outward"),
        )

    evaluate(CONVEXITY_THRESHOLD)
    for stiffness in BASE_D + args.stiffness:
        evaluate(Fraction(stiffness))
    for _ in range(args.refinement_rounds):
        lower, upper = signs()
        for index in range(1, 8):
            evaluate(lower + index * (upper - lower) / 8)
        if signs() == (lower, upper):
            break
    lo, hi = signs()
    if not lo < hi:
        raise ArithmeticError("certified signs contradict proven monotonicity")
    benchmark = Path(__file__).resolve().parents[1] / "data/central_refined.json"
    if hi < CONVEXITY_THRESHOLD:
        convexity_finding = "outward_for_all_strictly_positive_bare_curvatures"
    elif lo > CONVEXITY_THRESHOLD:
        convexity_finding = "opposite_signs_at_strictly_positive_bare_curvature_witnesses"
    else:
        convexity_finding = "unresolved"
    controls = {
        "strict_opposite_bracket_signs": lo < hi,
        "convexity_question_resolved": convexity_finding != "unresolved",
        "threshold_sign_consistent_with_bracket": (
            observed[CONVEXITY_THRESHOLD]["direction"] ==
            {"outward_for_all_strictly_positive_bare_curvatures": "outward",
             "opposite_signs_at_strictly_positive_bare_curvature_witnesses": "inward"}.get(convexity_finding)
        ),
        "positive_inward_lensing_slope": lens[0] > 0,
    }
    controls.update({
        f"D100_enclosed_within_prior_{name}_interval": ok
        for name, ok in benchmark_check(benchmark, tensor, lens, observed[Fraction(100)]).items()
    })
    return {
        "status": "PASS" if all(controls.values()) else "REVIEW_CONTROLS",
        "controls": controls,
        "platform": platform.platform(),
        "hostname": platform.node(),
        "python": platform.python_version(),
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "precision_bits": PRECISION,
        "cpu_affinity": sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
        "workers": args.workers,
        "y_cells": args.y_cells,
        "momentum_grid": grid,
        "momentum_points": len(points),
        "scalar_IR_cross_resolvent_upper_bound": decimal_bound(scalar_zero_bound.upper(), False),
        "tail_upper_bounds": {
            label: {
                "infrared": decimal_bound(infrared.upper(), False),
                "ultraviolet": decimal_bound(ultraviolet.upper(), False),
            }
            for label, infrared, ultraviolet in (
                ("scalar_force", scalar_ir, scalar_uv), ("tensor_force", tensor_ir, tensor_uv),
                ("tensor_lensing", lens_ir, lens_uv),
            )
        },
        "s": bounds_arb(S),
        "tensor_force_moment": bounds(tensor),
        "tensor_lensing_moment": bounds(lens),
        "inward_lensing_slope_per_energy": bounds_arb(arb_hull(lens) / (4 * arb.pi())),
        "bare_convexity_threshold": text_fraction(CONVEXITY_THRESHOLD),
        "convexity_finding": convexity_finding,
        "strict_D_star_bracket": {"lower": text_fraction(lo), "upper": text_fraction(hi)},
        "bracket_width": text_fraction(hi - lo),
        "points": [observed[stiffness] for stiffness in sorted(observed)],
        "input_SHA256": {"data/central_refined.json": file_hash(benchmark)},
        "implementation_SHA256": file_hash(Path(__file__)),
        "elapsed_seconds": time.monotonic() - start,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--y-cells", type=int, default=512)
    parser.add_argument("--subdivision", type=int, default=1)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--refinement-rounds", type=int, default=4)
    parser.add_argument("--stiffness", action="append", default=[])
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if min(args.y_cells, args.subdivision, args.workers) < 1 or args.refinement_rounds < 0:
        parser.error("require positive cell, subdivision and worker counts and nonnegative rounds")
    if any(Fraction(stiffness) <= 0 for stiffness in args.stiffness):
        parser.error("require finite positive D")
    result = calculate(args)
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    print(json.dumps({
        "status": result["status"], "strict_D_star_bracket": result["strict_D_star_bracket"],
        "elapsed_seconds": result["elapsed_seconds"], "receipt": str(args.output),
    }))


if __name__ == "__main__":
    main()
