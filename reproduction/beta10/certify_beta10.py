#!/usr/bin/env python3
"""Enclose the same-warp Paper G point-source forces at beta0=beta1=10."""
import argparse
import concurrent.futures
from fractions import Fraction
import hashlib
import json
import multiprocessing
from pathlib import Path
import platform
import time

import flint
from flint import arb

# These inherited routines depend on the frozen bulk profile; none use the
# inherited benchmark's beta, normalizations, stiffnesses or IR tail.
from inherited_convex_stiffness import (
    AMAX, EPS, PRECISION, X, X_TEXT, bounds_arb, momentum_grid, number,
    panel_coefficients, positive_transfer, ultraviolet_bound,
)
from certify import integrate, panel_rows


BETA = arb(10)
E2 = (-2 * X).exp()
# H = (epsilon/12) [2 X exp(-2 X y) - 1 + exp(-2 X)].
H0 = EPS * (2 * X - 1 + E2) / 12
H1 = EPS * ((2 * X + 1) * E2 - 1) / 12
# a0=a1=1, and the outward signs are sigma0=-1 and sigma1=+1.
N0 = 1 - 2 * BETA * H0
N1 = 1 + 2 * BETA * H1
S = N0 * N1
SPRINGS = 2 * BETA / (3 * N0), 2 * BETA / (3 * N1)
ENDPOINT_WEIGHTS = 1 / (X**2 * EPS), 1 / (X**2 * EPS * E2)
TENSOR_N = (1 + 2 * BETA).union(AMAX**2 + 2 * BETA)
SCALAR_ZERO_UPPER = (3 * S / (2 * (1 + 2 * BETA))).upper()

# Each pair contains the reciprocals of D0,D1. Zero is a saturation load.
SCALAR_CASES = (
    ("D0=3,D1=1/12", Fraction(1, 3), Fraction(12)),
    ("D0=3,D1=3", Fraction(1, 3), Fraction(1, 3)),
    ("D0=D1=2.440", Fraction(25, 61), Fraction(25, 61)),
    ("D0=3,D1=inf", Fraction(1, 3), Fraction(0)),
    ("D0=D1=inf", Fraction(0), Fraction(0)),
)


def reciprocal_enclosure(matrix, left, right):
    m00, m01, m10, m11 = matrix
    denominator = [
        m10[i] + m11[i] * left + right * (m00[i] + left * m01[i])
        for i in (0, 1)
    ]
    if not all(value > 0 for value in denominator):
        raise ArithmeticError("nonpositive transfer denominator")
    endpoints = (1 / denominator[1]).lower(), (1 / denominator[0]).upper()
    return tuple(tuple(int(part) for part in value.man_exp()) for value in endpoints)


def transfer_nodes(assignment):
    points, cells = assignment
    tensor_cells, scalar_cells = panel_coefficients(cells)
    width = arb(1) / cells
    inverse_stiffnesses = [
        (number(inverse_left), number(inverse_right))
        for _, inverse_left, inverse_right in SCALAR_CASES
    ]
    rows = []
    for point in points:
        k_squared = number(point)**2
        tensor = positive_transfer(tensor_cells, k_squared, width)
        scalar = positive_transfer(scalar_cells, k_squared, width)
        tensor_load = BETA * k_squared
        loads = [
            (SPRINGS[0] + 2 * ENDPOINT_WEIGHTS[0] * k_squared * inverse_left,
             SPRINGS[1] + 2 * ENDPOINT_WEIGHTS[1] * k_squared * inverse_right)
            for inverse_left, inverse_right in inverse_stiffnesses
        ]
        rows.append([reciprocal_enclosure(tensor, tensor_load, tensor_load)] + [
            reciprocal_enclosure(scalar, left, right) for left, right in loads
        ])
    return rows


def read_nodes(points, cells, workers):
    size = (len(points) + 4 * workers - 1) // (4 * workers)
    assignments = [(points[i:i + size], cells) for i in range(0, len(points), size)]
    if workers == 1:
        blocks = list(map(transfer_nodes, assignments))
    else:
        with concurrent.futures.ProcessPoolExecutor(
            max_workers=workers, mp_context=multiprocessing.get_context("spawn")
        ) as pool:
            blocks = list(pool.map(transfer_nodes, assignments))
    return [[tuple(arb(entry) for entry in pair) for pair in row]
            for block in blocks for row in block]


def tails(points, power, scalar):
    low, high = map(number, (points[0], points[-1]))
    if scalar:
        infrared = SCALAR_ZERO_UPPER * low**(power + 1) / (power + 1)
    else:
        infrared = low**(power - 1) / (2 * BETA * (power - 1))
    return infrared, ultraviolet_bound(high, power, scalar)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def classify(interval):
    if interval < 0:
        return "inward"
    if interval > 0:
        return "outward"
    return "unresolved"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=256)
    parser.add_argument("--grid-multiplier", type=int, default=1)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if min(args.cells, args.grid_multiplier, args.workers) < 1 or args.workers > 6:
        parser.error("positive cells, grid multiplier and worker count, at most six workers")
    if not (N0 > 0 and N1 > 0 and min(SPRINGS) > 0):
        raise ArithmeticError("positive coefficient precondition failed")
    start = time.monotonic()
    points, grid = momentum_grid(args.grid_multiplier)
    nodes = read_nodes(points, args.cells, args.workers)
    print(f"Computed {len(points)} outward-rounded momentum nodes.", flush=True)

    tensor_tail = tails(points, 4, False)
    scalar_tail = tails(points, 2, True)
    tensor_rows = panel_rows(points, nodes, 4, (0,))
    scalar_rows = panel_rows(points, nodes, 2, tuple(range(1, 1 + len(SCALAR_CASES))))
    finite_cases = panel_rows(points, nodes, 2, (1, 2))
    results = {}
    raw_moments = {}
    for radius, rows, names in (
        (0, scalar_rows, [case[0] for case in SCALAR_CASES]),
        (4, finite_cases, [case[0] for case in SCALAR_CASES[:2]]),
    ):
        tensor = integrate(tensor_rows, arb(radius), False, tensor_tail)[0]
        scalar_moments = integrate(rows, arb(radius), False, scalar_tail)
        target = 6 * S * tensor
        raw_moments[str(radius)] = {
            "tensor_force_moment": bounds_arb(tensor),
            "tensor_force_moment_times_6s": bounds_arb(target),
        }
        results[str(radius)] = {}
        for name, scalar in zip(names, scalar_moments):
            difference = scalar - target
            force = difference / (54 * arb.pi()**2 * S)
            results[str(radius)][name] = {
                "scalar_force_moment": bounds_arb(scalar),
                "scalar_minus_6s_tensor": bounds_arb(difference),
                "outward_acceleration_per_energy_per_radius": bounds_arb(force),
                "direction": classify(force),
            }
            print(f"R={radius} {name}: {classify(force)} {bounds_arb(force)}", flush=True)

    lens_tail = tails(points, 3, False)
    lens_rows = panel_rows(points, nodes, 3, (0,))
    lens_slope = integrate(lens_rows, arb(0), False, lens_tail)[0] / (4 * arb.pi())
    receipt_dir = Path(__file__).resolve().parent
    case_data = [{
        "case": name,
        "reciprocal_D0": str(left),
        "reciprocal_D1": str(right),
    } for name, left, right in SCALAR_CASES]
    result = {
        "beta0_and_beta1": "10",
        "X": X_TEXT,
        "epsilon": "0.01",
        "source": "Same prescribed conserved positive point worldline at rest on boundary 1; empty receiver 0.",
        "observable": "Outward-positive a_R^(1)/(E R); at R=0, its regular center limit.",
        "settings": {
            "bulk_cells": args.cells,
            "grid_multiplier": args.grid_multiplier,
            "momentum_grid": grid,
            "momentum_points": len(points),
            "precision_bits": PRECISION,
        },
        "runtime": {
            "workers": args.workers,
            "python": platform.python_version(),
            "python_flint": flint.__version__,
            "flint": flint.__FLINT_VERSION__,
            "elapsed_seconds": time.monotonic() - start,
        },
        "background_and_normalization": {
            "H0": bounds_arb(H0), "H1": bounds_arb(H1),
            "n0": bounds_arb(N0), "n1": bounds_arb(N1), "s": bounds_arb(S),
            "tensor_normalization_N_bounds": bounds_arb(TENSOR_N),
            "scalar_kappa0": bounds_arb(SPRINGS[0]), "scalar_kappa1": bounds_arb(SPRINGS[1]),
            "scalar_w0": bounds_arb(ENDPOINT_WEIGHTS[0]),
            "scalar_w1": bounds_arb(ENDPOINT_WEIGHTS[1]),
            "scalar_R_at_0_upper_bound": bounds_arb(SCALAR_ZERO_UPPER),
        },
        "force_tail_upper_bounds": {
            sector: dict(zip(("IR", "UV"), map(bounds_arb, pair)))
            for sector, pair in (
                ("tensor_k4", tensor_tail), ("scalar_k2_all_stiffnesses", scalar_tail),
                ("lensing_tensor_k3", lens_tail),
            )
        },
        "case_inputs": case_data,
        "bare_curvatures_for_examples": {
            "D0=3": bounds_arb(3 - 2 * X),
            "D1=1/12": bounds_arb(arb(1) / 12 + 2 * X),
            "D1=3": bounds_arb(3 + 2 * X),
        },
        "tensor_moments_by_radius": raw_moments,
        "inward_lensing_slope_per_energy": bounds_arb(lens_slope),
        "results_by_radius": results,
        "sha256": {
            name: sha256(receipt_dir / name)
            for name in ("certify_beta10.py", "certify.py", "inherited_convex_stiffness.py")
        },
    }
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
