#!/usr/bin/env python3
"""Enclose the Paper G same-warp force sign changes on the common-beta path."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import hashlib
import json
import multiprocessing
from pathlib import Path
import platform
import time

import flint
from flint import arb

from inherited_convex_stiffness import (
    AMAX, EPS, PRECISION, X, X_TEXT, bounds_arb, momentum_grid, number,
    panel_coefficients, positive_transfer, ultraviolet_bound,
)
from certify import window


E2 = (-2 * X).exp()
H0 = EPS * (2 * X - 1 + E2) / 12
H1 = EPS * ((2 * X + 1) * E2 - 1) / 12
SCALAR_SPECTRAL_LOAD = (
    2 / (3 * X**2 * EPS), 2 / (3 * X**2 * EPS * E2),
)
GLOBAL = Fraction(10), Fraction(100)
DEFAULT_BRACKETS = (
    (Fraction("90.65"), Fraction("91.65")),
    (Fraction("95.98"), Fraction("96.98")),
)
RADII = 0, 4
SOURCES = ("certify_beta_brackets.py", "certify.py", "inherited_convex_stiffness.py")


def hash_file(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_hashes():
    folder = Path(__file__).resolve().parent
    return {name: hash_file(folder / name) for name in SOURCES}


def transfer_block(assignment):
    """Serialize dyadic endpoint bounds of the two beta-independent matrices."""
    points, cells = assignment
    tensor_panels, scalar_panels = panel_coefficients(cells)
    width = arb(1) / cells
    rows = []
    for point in points:
        k2 = number(point)**2
        rows.append([
            [[tuple(int(part) for part in endpoint.man_exp()) for endpoint in pair]
             for pair in positive_transfer(panels, k2, width)]
            for panels in (tensor_panels, scalar_panels)
        ])
    return rows


def bulk_data(points, cells, workers, cache):
    """Load the cache for this exact grid and source, or compute it in parallel."""
    metadata = {
        "generator": source_hashes(),
        "precision_bits": PRECISION,
        "arithmetic_versions": [flint.__version__, flint.__FLINT_VERSION__],
        "bulk_cells": cells,
        "momentum_points": list(map(str, points)),
    }
    if cache and cache.exists():
        cached = json.loads(cache.read_text())
        if cached["metadata"] != metadata or len(cached["matrix_nodes"]) != len(points):
            raise ValueError("the transfer cache has different inputs")
        rows = cached["matrix_nodes"]
        print(f"Loaded {len(rows)} beta-independent transfer pairs.", flush=True)
    else:
        size = (len(points) + 4 * workers - 1) // (4 * workers)
        assignments = [(points[i:i + size], cells) for i in range(0, len(points), size)]
        if workers == 1:
            rows = [row for block in map(transfer_block, assignments) for row in block]
        else:
            with ProcessPoolExecutor(
                max_workers=workers, mp_context=multiprocessing.get_context("spawn")
            ) as pool:
                rows = [row for block in pool.map(transfer_block, assignments) for row in block]
        print(f"Computed {len(rows)} beta-independent transfer pairs.", flush=True)
        if cache:
            with cache.open("x") as stream:
                json.dump({"metadata": metadata, "matrix_nodes": rows}, stream)
                stream.write("\n")
    # Each scalar/tensor node is prepared as the lower and upper matrix.
    return [
        [tuple(tuple(arb(tuple(endpoint)) for endpoint in matrix) for matrix in zip(*sector))
         for sector in row]
        for row in rows
    ]


def endpoint_factors(beta):
    return 1 - 2 * beta * H0, 1 + 2 * beta * H1


def denominator(matrix, left, right):
    m00, m01, m10, m11 = matrix
    return m10 + m11 * left + right * (m00 + left * m01)


def nodal_bounds(nodes, squares, beta_left, beta_right):
    """Bound every node for the entire beta box using monotone positive loads."""
    beta_lo, beta_hi = map(number, (beta_left, beta_right))
    n_lo_beta = endpoint_factors(beta_lo)
    n_hi_beta = endpoint_factors(beta_hi)
    if not (H0 > 0 and H1 < 0 and all(factor > 0 for factor in n_hi_beta)):
        raise ArithmeticError("nonpositive endpoint normalization")
    spring_lo = [2 * beta_lo / (3 * factor) for factor in n_lo_beta]
    spring_hi = [2 * beta_hi / (3 * factor) for factor in n_hi_beta]
    s = (n_hi_beta[0] * n_hi_beta[1]).union(n_lo_beta[0] * n_lo_beta[1])
    if not s > 0:
        raise ArithmeticError("failed to enclose positive scalar prefactor")
    tensor, scalar = [], []
    for (tensor_pair, scalar_pair), k2 in zip(nodes, squares, strict=True):
        tensor_lo, tensor_hi = beta_lo * k2, beta_hi * k2
        scalar_spectral = [coefficient * k2 for coefficient in SCALAR_SPECTRAL_LOAD]
        scalar_lo = [spring + term for spring, term in zip(spring_lo, scalar_spectral)]
        scalar_hi = [spring + term for spring, term in zip(spring_hi, scalar_spectral)]
        for matrix, left, right, result in (
            (tensor_pair, [tensor_lo] * 2, [tensor_hi] * 2, tensor),
            (scalar_pair, scalar_lo, scalar_hi, scalar),
        ):
            lower = denominator(matrix[0], *left)
            upper = denominator(matrix[1], *right)
            if not (lower > 0 and upper > 0):
                raise ArithmeticError("nonpositive transfer denominator")
            result.append(((1 / upper).lower(), (1 / lower).upper()))
    return tensor, scalar, s


def momentum_panels(points, power):
    """Precompute exact polynomial weights and enclosures of signed window data."""
    panels = []
    for lo, hi in zip(points, points[1:]):
        weight, first, second = (
            (hi**j - lo**j) / j for j in range(power + 1, power + 4)
        )
        mean = first / weight
        variance = second / weight - mean**2
        deviation = max(mean - lo, hi - mean)
        x_mean, spread = number(4 * mean), number(4 * deviation)
        h, hp = window(x_mean)
        window_average_error = number(16 * variance / 10)
        window_absolute_supremum = min(
            arb(1), (abs(h) + abs(hp) * spread + spread**2 / 10).upper(),
        )
        panels.append((number(weight), h, window_average_error, window_absolute_supremum))
    return panels


def moments(nodal, panels, tails):
    """Integrate by positive comparison and the weighted-mean window bound."""
    central_lo, central_hi, finite = arb(0), arb(0), arb(0)
    for outgoing, incoming, panel in zip(nodal, nodal[1:], panels):
        lower, upper = incoming[0], outgoing[1]
        if not 0 < lower <= upper:
            raise ArithmeticError("invalid monotone momentum panel enclosure")
        weight, h, h_error, h_supremum = panel
        central_lo += weight * lower
        central_hi += weight * upper
        mid, halfspan = (upper + lower) / 2, (upper - lower) / 2
        window_error = mid * h_error + halfspan * h_supremum
        finite += weight * (mid * h + arb(0, window_error.upper()))
    tail_cap = sum(tails).upper()
    return central_lo.lower().union((central_hi + tail_cap).upper()), (
        finite + arb(0, tail_cap)
    )


class ForceEnclosure:
    def __init__(self, points, bulk):
        self.bulk = bulk
        self.squares = [number(point)**2 for point in points]
        self.tensor_panels = momentum_panels(points, 4)
        self.scalar_panels = momentum_panels(points, 2)
        self.k_low = number(points[0])
        self.tensor_uv = ultraviolet_bound(number(points[-1]), 4, False)
        self.scalar_uv = ultraviolet_bound(number(points[-1]), 2, True)
        self.save = {}

    def evaluate(self, beta_lower, beta_upper):
        key = beta_lower, beta_upper
        if key in self.save:
            return self.save[key]
        tensor_nodes, scalar_nodes, s = nodal_bounds(self.bulk, self.squares, *key)
        beta = number(beta_lower)
        tensor_ir = self.k_low**3 / (6 * beta)
        # R_S(0) = 3s/(2N) with N >= 1 + 2 beta, and R_S decreases in k.
        scalar_ir = s.upper() * self.k_low**3 / (2 * (1 + 2 * beta))
        tensor = moments(tensor_nodes, self.tensor_panels, (tensor_ir, self.tensor_uv))
        scalar = moments(scalar_nodes, self.scalar_panels, (scalar_ir, self.scalar_uv))
        force = tuple(
            (s_value / s - 6 * t_value) / (54 * arb.pi()**2)
            for s_value, t_value in zip(scalar, tensor)
        )
        self.save[key] = force
        return force


def box_record(left, right, values):
    return {"beta": [str(left), str(right)], "force": [bounds_arb(value) for value in values]}


def certify_intervals(evaluate, left, right, index, sign, min_width):
    """Partition a beta interval by bisection, preserving all unresolved boxes."""
    pending = [(left, right)]
    accepted, unresolved = [], []
    while pending:
        lo, hi = pending.pop()
        values = evaluate(lo, hi)
        if sign * values[index] > 0:
            accepted.append(box_record(lo, hi, values))
            continue
        if hi - lo <= min_width or any(
            not sign * evaluate(beta, beta)[index] > 0 for beta in (lo, hi)
        ):
            unresolved.append(box_record(lo, hi, values))
            continue
        mid = (lo + hi) / 2
        pending.extend(((mid, hi), (lo, mid)))
    return {"certified": accepted, "unresolved": unresolved}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=2048)
    parser.add_argument("--grid-multiplier", type=int, default=4)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--center", nargs=2, type=Fraction, default=DEFAULT_BRACKETS[0])
    parser.add_argument("--radius-four", nargs=2, type=Fraction, default=DEFAULT_BRACKETS[1])
    parser.add_argument("--min-beta-width", type=Fraction, default=Fraction(1, 128))
    parser.add_argument("--cover", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if min(args.cells, args.grid_multiplier, args.workers) < 1 or args.workers > 6:
        parser.error("positive cell and worker counts and at most six workers are required")
    left_c, right_c = args.center
    left_r, right_r = args.radius_four
    if not GLOBAL[0] < left_c < right_c < left_r < right_r < GLOBAL[1]:
        parser.error("expected two disjoint ordered brackets inside (10, 100)")
    if args.min_beta_width <= 0:
        parser.error("minimum beta width must be positive")
    start = time.monotonic()
    points, grid = momentum_grid(args.grid_multiplier)
    bulk = bulk_data(points, args.cells, args.workers, args.cache)
    engine = ForceEnclosure(points, bulk)
    anchors = (
        GLOBAL[0], left_c, right_c, Fraction(95), left_r, right_r, GLOBAL[1],
    )
    witnesses = {}
    for beta in sorted(set(anchors)):
        values = engine.evaluate(beta, beta)
        witnesses[str(beta)] = box_record(beta, beta, values)
        print(f"beta={beta}: {[bounds_arb(value) for value in values]}", flush=True)
    brackets = {}
    for index, (lo, hi) in enumerate((args.center, args.radius_four)):
        negative, positive = engine.evaluate(lo, lo)[index], engine.evaluate(hi, hi)[index]
        brackets[str(RADII[index])] = {
            "beta": [str(lo), str(hi)],
            "lower_endpoint_force": bounds_arb(negative),
            "upper_endpoint_force": bounds_arb(positive),
            "strict_negative_to_positive": negative < 0 and positive > 0,
        }
    coverage = {}
    if args.cover:
        for index, (lo, hi) in enumerate((args.center, args.radius_four)):
            for label, a, b, sign in (
                ("inward", GLOBAL[0], lo, -1), ("outward", hi, GLOBAL[1], 1),
            ):
                result = certify_intervals(
                    engine.evaluate, a, b, index, sign, args.min_beta_width,
                )
                coverage.setdefault(str(RADII[index]), {})[label] = result
                print(
                    f"R={RADII[index]} {label}: {len(result['certified'])} certified "
                    f"boxes, {len(result['unresolved'])} unresolved boxes.",
                    flush=True,
                )
    endpoints_low = endpoint_factors(number(GLOBAL[0]))
    endpoints_high = endpoint_factors(number(GLOBAL[1]))
    runtime = {
        "workers": args.workers,
        "python": platform.python_version(),
        "python_flint": flint.__version__,
        "flint": flint.__FLINT_VERSION__,
        "elapsed_seconds": time.monotonic() - start,
    }
    result = {
        "parameters": {
            "X": X_TEXT,
            "epsilon": "0.01",
            "D0_and_D1": "3",
            "beta0_and_beta1": "common beta in [10, 100]",
            "a0_and_a1": "1",
            "source": "Conserved positive point worldline at rest on wall 1, empty receiver 0.",
            "positive_bare_curvatures": 3 - 2 * X > 0 and 3 + 2 * X > 0,
            "n0_n1_at_beta_10": [bounds_arb(value) for value in endpoints_low],
            "n0_n1_at_beta_100": [bounds_arb(value) for value in endpoints_high],
            "tensor_normalization_N_bounds": bounds_arb(
                (1 + 2 * number(GLOBAL[0])).union(AMAX**2 + 2 * number(GLOBAL[1])),
            ),
        },
        "force": "Outward-positive a_R^(1)/(E R); at R=0 its regular center limit.",
        "radius_order": RADII,
        "settings": {
            "bulk_cells": args.cells,
            "momentum_grid_multiplier": args.grid_multiplier,
            "momentum_grid": grid,
            "momentum_nodes": len(points),
            "precision_bits": PRECISION,
            "minimum_beta_box_width": str(args.min_beta_width),
        },
        "uniform_UV_tail_caps_before_prefactors": {
            "tensor": bounds_arb(engine.tensor_uv),
            "scalar": bounds_arb(engine.scalar_uv),
        },
        "reported_point_witnesses": witnesses,
        "brackets": brackets,
        "beta_exterior_coverage": coverage,
        "sha256": source_hashes(),
        "runtime": runtime,
    }
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    print(f"Wrote {args.output} in {runtime['elapsed_seconds']:.1f} seconds.", flush=True)


if __name__ == "__main__":
    main()
