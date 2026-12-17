#!/usr/bin/env python3
"""Certify Paper G's opposite point-source forces over a continuous radius interval."""
import argparse
import concurrent.futures
from fractions import Fraction
import hashlib
import json
import multiprocessing
from pathlib import Path
import platform

import flint
from flint import arb

from inherited_convex_stiffness import (
    BETA, PRECISION, S, SCALAR_WEIGHTS, SPRINGS, X,
    bounds_arb, momentum_grid, number, panel_coefficients, positive_transfer,
    ultraviolet_bound,
)


def transfer_nodes(assignment):
    points, cells = assignment
    tensor_panels, scalar_panels = panel_coefficients(cells)
    width = arb(1) / cells
    rows = []
    for point in points:
        k2 = number(point)**2
        tensor = positive_transfer(tensor_panels, k2, width)
        scalar = positive_transfer(scalar_panels, k2, width)
        loads = (
            (BETA * k2, BETA * k2),
            (SPRINGS[0] + 2 * SCALAR_WEIGHTS[0] * k2 / 3,
             SPRINGS[1] + 24 * SCALAR_WEIGHTS[1] * k2),
            (SPRINGS[0] + 2 * SCALAR_WEIGHTS[0] * k2 / 3,
             SPRINGS[1] + 2 * SCALAR_WEIGHTS[1] * k2 / 3),
        )
        pairs = []
        for transfer, (left, right) in zip((tensor, scalar, scalar), loads):
            m00, m01, m10, m11 = transfer
            denominator = [
                m10[i] + left * m11[i] + right * (m00[i] + left * m01[i])
                for i in range(2)
            ]
            if not all(value > 0 for value in denominator):
                raise ArithmeticError("nonpositive transfer denominator")
            lo, hi = (1 / denominator[1]).lower(), (1 / denominator[0]).upper()
            pairs.append(tuple(tuple(int(z) for z in v.man_exp()) for v in (lo, hi)))
        rows.append(pairs)
    return rows


def read_nodes(points, cells, workers):
    size = (len(points) + 4 * workers - 1) // (4 * workers)
    assignments = [(points[i:i + size], cells) for i in range(0, len(points), size)]
    if workers == 1:
        blocks = map(transfer_nodes, assignments)
        return [[tuple(arb(item) for item in pair) for pair in row]
                for block in blocks for row in block]
    with concurrent.futures.ProcessPoolExecutor(
        max_workers=workers, mp_context=multiprocessing.get_context("spawn")
    ) as pool:
        return [[tuple(arb(item) for item in pair) for pair in row]
                for block in pool.map(transfer_nodes, assignments) for row in block]


def panel_rows(points, nodes, power, channels):
    rows = []
    for lo, hi, vertex_lo, vertex_hi in zip(points, points[1:], nodes, nodes[1:]):
        moments = [(hi**j - lo**j) / j for j in range(power + 1, power + 4)]
        weight, first, second = moments
        mean = first / weight
        variance = second / weight - mean**2
        deviation = max(mean - lo, hi - mean)
        amplitudes = []
        for channel in channels:
            lower, upper = vertex_hi[channel][0], vertex_lo[channel][1]
            if not 0 < lower <= upper:
                raise ArithmeticError("invalid monotone momentum panel enclosure")
            amplitudes.append(((upper + lower) / 2, (upper - lower) / 2))
        rows.append((number(weight), number(mean), number(variance),
                     number(deviation), amplitudes))
    return rows


def tail(points, power, scalar):
    low, high = map(number, (points[0], points[-1]))
    if scalar:
        # R_S(0) = 3s/(2N) < 1/200, N > 200, and R_S is decreasing.
        infrared = low**(power + 1) / (200 * (power + 1))
    else:
        # G_T(k) <= 1/(2 beta k^2).
        infrared = low**(power - 1) / (2 * BETA * (power - 1))
    return infrared, ultraviolet_bound(high, power, scalar)


def window(x):
    """Return h(x) and h'(x) from the top-hat cosine identity."""
    if x == 0:
        return arb(1), arb(0)
    sine, cosine = x.sin_cos()
    return (
        3 * (sine - x * cosine) / x**3,
        3 * ((x**2 - 3) * sine + 3 * x * cosine) / x**4,
    )


def integrate(rows, radius, derivative, tails):
    """Bound the integral on every momentum panel, and then both infinite tails."""
    total = [arb(0) for _ in rows[0][-1]]
    for weight, mean, variance, deviation, amplitudes in rows:
        h, hp = window(mean * radius)
        spread = deviation * abs(radius)
        if derivative:
            center = hp
            average_error = radius**2 * variance / 16
            window_abs = min(arb(3) / 8, (abs(hp) + spread / 5).upper())
        else:
            center = h
            average_error = radius**2 * variance / 10
            window_abs = min(arb(1), (abs(h) + abs(hp) * spread + spread**2 / 10).upper())
        for i, (amplitude, error) in enumerate(amplitudes):
            remainder = amplitude * average_error + error * window_abs
            total[i] += weight * (amplitude * center + arb(0, remainder.upper()))
    multiplier = arb(3) / 8 if derivative else arb(1)
    # At R=0 the exact window is +1, so both tails contribute positively.
    omitted = multiplier * sum(tails)
    if radius == 0 and not derivative:
        return [value + arb(0).union(omitted.upper()) for value in total]
    return [value + arb(0, omitted.upper()) for value in total]


def derivative_bound(rows, tails, window_denominator):
    upper = [sum(weight * sum(amplitudes[i]) for weight, _, _, _, amplitudes in rows)
             for i in range(len(rows[0][-1]))]
    return [(value + sum(tails)) / window_denominator for value in upper]


def scientific_data(args):
    points, grid = momentum_grid(args.grid_multiplier)
    nodes = read_nodes(points, args.cells, args.workers)
    print(f"Computed {len(points)} outward-rounded momentum nodes.", flush=True)
    if not S < arb(2) / 3:
        raise ArithmeticError("scalar infrared bound needs s < 2/3")
    # Each radius derivative adds one power of k to the moment.
    tensor_panels = {p: panel_rows(points, nodes, p, (0,)) for p in (4, 5, 6, 7)}
    scalar_panels = {p: panel_rows(points, nodes, p, (1, 2)) for p in (2, 3, 4, 5)}
    tensor_tails = {p: tail(points, p, False) for p in (4, 5, 6, 7)}
    scalar_tails = {p: tail(points, p, True) for p in (2, 3, 4, 5)}
    scale = 1 / (54 * arb.pi()**2 * S)

    def evaluate(radius, derivative=False):
        n = int(derivative)
        tensor = integrate(tensor_panels[4 + n], number(radius), derivative, tensor_tails[4 + n])[0]
        scalars = integrate(scalar_panels[2 + n], number(radius), derivative, scalar_tails[2 + n])
        return tuple((scalar - 6 * S * tensor) * scale for scalar in scalars)

    def global_derivative(order, denominator):
        tensor = derivative_bound(tensor_panels[4 + order], tensor_tails[4 + order], denominator)[0]
        scalars = derivative_bound(scalar_panels[2 + order], scalar_tails[2 + order], denominator)
        return tuple(((scalar + 6 * S * tensor) * scale).upper() for scalar in scalars)

    global_second = global_derivative(2, 5)
    global_third = global_derivative(3, 8)
    recorded_tails = {
        sector: {str(power): {side: bounds_arb(value) for side, value in zip(("IR", "UV"), pair)}
                 for power, pair in tails.items()}
        for sector, tails in (("tensor", tensor_tails), ("scalar", scalar_tails))
    }
    return evaluate, global_second, global_third, grid, len(points), recorded_tails


def expanded(value, error):
    return value + arb(0, error.upper())


def interpolate(left, right, cap, width):
    return expanded(left.union(right), cap * number(width)**2 / 8)


def cover(args, evaluate, global_second, global_third):
    point_cache = {}

    def force(radius):
        if radius not in point_cache:
            point_cache[radius] = evaluate(radius)
        return point_cache[radius]

    def signed_pair(values):
        return values[0] < 0 and values[1] > 0

    near = args.near
    left, right = args.left, args.right
    if not 0 < near < left < right:
        raise ValueError("require 0 < near < left < right")
    central = force(Fraction(0))
    near_all = tuple(expanded(value, cap * number(near)**2 / 2)
                     for value, cap in zip(central, global_second))
    left_values, right_values = force(left), force(right)
    root_soft = interpolate(left_values[0], right_values[0], global_second[0], right - left)
    derivative_count = max(1, -((left - right) // Fraction(1, 25)))
    step = (right - left) / derivative_count
    derivative_nodes = [left + i * step for i in range(derivative_count + 1)]
    derivative_values = [evaluate(radius, derivative=True)[1] for radius in derivative_nodes]
    derivative_slabs = [
        interpolate(a, b, global_third[1], step)
        for a, b in zip(derivative_values, derivative_values[1:])
    ]
    root_derivative = arb(min(v.lower() for v in derivative_slabs)).union(
        max(v.upper() for v in derivative_slabs)
    )
    print("Near zero:", [bounds_arb(v) for v in near_all], flush=True)
    print("Root lower endpoint:", [bounds_arb(v) for v in left_values], flush=True)
    print("Root upper endpoint:", [bounds_arb(v) for v in right_values], flush=True)
    print("Hard derivative on root slab:", bounds_arb(root_derivative), flush=True)
    if not signed_pair(near_all):
        raise ArithmeticError("near-zero sign check failed")
    if not (signed_pair(left_values) and right_values[1] < 0 and root_derivative < 0 and root_soft < 0):
        raise ArithmeticError("root bracket or uniqueness sign check failed")
    accepted = []
    remaining = [(near, left)]
    while remaining:
        begin, end = remaining.pop()
        enclosing = tuple(interpolate(a, b, cap, end - begin)
                          for a, b, cap in zip(force(begin), force(end), global_second))
        if signed_pair(enclosing):
            accepted.append({
                "radius": [str(begin), str(end)],
                "soft": bounds_arb(enclosing[0]),
                "hard": bounds_arb(enclosing[1]),
            })
            continue
        if not signed_pair(force(begin)) or not signed_pair(force(end)):
            raise ArithmeticError(f"unresolved point sign in a required slab: {begin}, {end}")
        if end - begin < Fraction(1, 100000):
            raise ArithmeticError(f"unresolved radius slab: {begin}, {end}")
        midpoint = (begin + end) / 2
        remaining.extend(((midpoint, end), (begin, midpoint)))
    return {
        "center_limits_soft_and_hard": [bounds_arb(value) for value in central],
        "near_zero": {
            "radius": ["0", str(near)],
            "soft": bounds_arb(near_all[0]),
            "hard": bounds_arb(near_all[1]),
        },
        "radius_slabs": accepted,
        "first_root_bracket": {
            "radius": [str(left), str(right)],
            "hard_left": bounds_arb(left_values[1]),
            "hard_right": bounds_arb(right_values[1]),
            "hard_derivative_throughout": bounds_arb(root_derivative),
            "hard_derivative_slabs": [
                {"radius": [str(a), str(b)], "derivative": bounds_arb(v)} for a, b, v in
                zip(derivative_nodes, derivative_nodes[1:], derivative_slabs)
            ],
            "soft_throughout": bounds_arb(root_soft),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=1024)
    parser.add_argument("--grid-multiplier", type=int, default=2)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--near", type=Fraction, default=Fraction(1, 4))
    parser.add_argument("--left", type=Fraction, default=Fraction("4.36"))
    parser.add_argument("--right", type=Fraction, default=Fraction("4.47"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if min(args.cells, args.grid_multiplier, args.workers) < 1:
        parser.error("positive panel count, grid multiplier and worker count required")
    evaluate, global_second, global_third, grid, count, tails = scientific_data(args)
    ranges = cover(args, evaluate, global_second, global_third)
    result = {
        "method": "full untruncated point-source static response, cooperative transfer bounds, Arb intervals",
        "what_is_bounded": "outward a_R^(1)/(E R) in interval units",
        "runtime": {
            "python": platform.python_version(),
            "python_flint": flint.__version__,
            "flint": flint.__FLINT_VERSION__,
            "machine": platform.machine(),
        },
        "parameters": {
            "X": "1.4107196860610394", "epsilon": "0.01",
            "beta": "100", "receiver_D0": "3", "soft_D1": "1/12", "hard_D1": "3",
            "bare_U0_positive": 3 - 2 * X > 0,
            "bare_soft_U1_positive": 1 / arb(12) + 2 * X > 0,
            "bare_hard_U1_positive": 3 + 2 * X > 0,
        },
        "settings": {
            "arb_bits": PRECISION,
            "bulk_cells": args.cells,
            "momentum_grid": grid,
            "momentum_nodes": count,
        },
        "tail_bounds_before_window_and_force_prefactors": tails,
        "global_second_radius_derivative_bounds_soft_and_hard": [bounds_arb(v) for v in global_second],
        "global_third_radius_derivative_bounds_soft_and_hard": [bounds_arb(v) for v in global_third],
        "sha256": {
            name: hashlib.sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
            for name in ("certify.py", "inherited_convex_stiffness.py")
        },
        **ranges,
    }
    with args.output.open("x") as output:
        output.write(json.dumps(result, indent=2) + "\n")
    print(f"Certified {len(ranges['radius_slabs'])} contiguous radius slabs.", flush=True)


if __name__ == "__main__":
    main()
