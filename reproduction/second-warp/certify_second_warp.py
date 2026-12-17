#!/usr/bin/env python3
"""Certify F(4) for the two fixed wall pairs on the second Paper G warp."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import hashlib
import json
from math import factorial
from multiprocessing import get_context
from pathlib import Path
import platform
import sys

import flint
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "upstream"))
from certify import integrate, panel_rows
from inherited_convex_stiffness import bounds_arb, momentum_grid, number, positive_transfer

INPUT_PATH = HERE / "inputs.json"
INPUTS = json.loads(INPUT_PATH.read_text())
SELECTED = INPUTS["selected_background"]
ctx.prec = INPUTS["precision_bits"]


def input_number(text):
    return number(Fraction(text))


def background(epsilon_text):
    x = input_number(SELECTED["X"])
    eps = input_number(epsilon_text)
    beta = tuple(input_number(item) for item in SELECTED["beta"])
    decay = (-2 * x).exp()
    h = (eps * (2 * x - 1 + decay) / 12,
         eps * ((2 * x + 1) * decay - 1) / 12)
    n = (1 - 2 * beta[0] * h[0], 1 + 2 * beta[1] * h[1])
    return x, eps, beta, decay, h, n


def positivity():
    x, eps, beta, decay, h, n = background(SELECTED["epsilon"])
    unused_x, unused_eps, unused_beta, unused_decay, rejected_h, rejected_n = background(
        INPUTS["admissibility_only_rejected_epsilon"]
    )
    if not (x > 0 and eps > 0 and min(beta) > 0 and 0 < decay < 1
            and h[0] > 0 > h[1] and min(n) > 0 and max(rejected_n) < 0):
        raise ArithmeticError("background positivity or recorded rejected endpoint check failed")
    springs = tuple(2 * b / (3 * nb) for b, nb in zip(beta, n))
    weight = (1 / (x**2 * eps), 1 / (x**2 * eps * decay))
    cases = {}
    for label, pair in INPUTS["stiffnesses"].items():
        d = tuple(input_number(item) for item in pair)
        curvatures = (d[0] - 2 * x, d[1] + 2 * x)
        rho = tuple(2 * w / db for w, db in zip(weight, d))
        if not (min(d) > 0 and min(curvatures) > 0 and min(rho) > 0 and min(springs) > 0):
            raise ArithmeticError(f"nonpositive reduced norm or bare curvature for {label}")
        cases[label] = {"rho": list(map(bounds_arb, rho)),
                        "bare_wall_curvatures": list(map(bounds_arb, curvatures))}
    return {
        "H": list(map(bounds_arb, h)),
        "n": list(map(bounds_arb, n)),
        "s": bounds_arb(n[0] * n[1]),
        "tensions": list(map(bounds_arb, (-3 * h[0], 3 * h[1]))),
        "kappa": list(map(bounds_arb, springs)),
        "w_endpoints": list(map(bounds_arb, weight)),
        "N": bounds_arb((sum(beta) + 1).union(sum(beta) + (eps / 6).exp())),
        "epsilon_endpoint_zeros": [
            bounds_arb(eps / (1 - nb)) for nb in n
        ],
        "rejected_epsilon_n": list(map(bounds_arb, rejected_n)),
        "rejected_epsilon_H": list(map(bounds_arb, rejected_h)),
        "stiffness_cases": cases,
    }


def coefficient_panels(cells, x, eps, decay):
    tables = [[], []]
    for index in range(cells):
        y = (arb(index) / cells).union(arb(index + 1) / cells)
        local_decay = (-2 * x * y).exp()
        a = (eps * (1 - local_decay - y * (1 - decay)) / 12).exp()
        phi_prime_squared = x**2 * eps * local_decay
        entries = (
            (1 / a**4, arb(0), a**2),
            (a**2 * phi_prime_squared, 2 / (3 * a**2), 1 / (a**4 * phi_prime_squared)),
        )
        for table, coeff in zip(tables, entries):
            lower = tuple(value.lower() for value in coeff)
            upper = tuple(value.upper() for value in coeff)
            if not (lower[0] > 0 and lower[1] >= 0 and lower[2] > 0):
                raise ArithmeticError("bulk transfer lost cooperation")
            table.append((lower, upper))
    return tables


def transfer_chunk(assignment):
    points, cells = assignment
    x, eps, beta, decay, _, n = background(SELECTED["epsilon"])
    kappa = tuple(2 * b / (3 * nb) for b, nb in zip(beta, n))
    w = (1 / (x**2 * eps), 1 / (x**2 * eps * decay))
    rho = [tuple(2 * wb / input_number(db) for wb, db in zip(w, pair))
           for pair in INPUTS["stiffnesses"].values()]
    tensor, scalar = coefficient_panels(cells, x, eps, decay)
    width = arb(1) / cells
    result = []
    for point in points:
        k2 = number(point)**2
        mt = positive_transfer(tensor, k2, width)
        ms = positive_transfer(scalar, k2, width)
        tensor_loads = tuple(b * k2 for b in beta)
        scalar_loads = [tuple(kb + rb * k2 for kb, rb in zip(kappa, pair)) for pair in rho]
        channels = []
        for matrix, (left, right) in zip((mt, ms, ms), (tensor_loads, *scalar_loads)):
            m00, m01, m10, m11 = matrix
            denominator = [m10[i] + left * m11[i] + right * (m00[i] + left * m01[i])
                           for i in range(2)]
            if not all(value > 0 for value in denominator):
                raise ArithmeticError("positive transfer denominator could not be certified")
            lo, hi = (1 / denominator[1]).lower(), (1 / denominator[0]).upper()
            channels.append(tuple(tuple(int(part) for part in v.man_exp()) for v in (lo, hi)))
        result.append(channels)
    return result


def transfer_nodes(points, cells, workers):
    chunk_size = (len(points) + 4 * workers - 1) // (4 * workers)
    jobs = [(points[i:i + chunk_size], cells) for i in range(0, len(points), chunk_size)]
    if workers == 1:
        return [row for chunk in map(transfer_chunk, jobs) for row in chunk]
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
        return [row for chunk in pool.map(transfer_chunk, jobs) for row in chunk]


def uv_bound(high, power, inverse_a_min, q_over_k2_min):
    f, g = inverse_a_min, q_over_k2_min
    c = (f * g).sqrt()
    degree = power - 1
    polynomial = sum(arb(factorial(degree) // factorial(degree - j))
                     * high**(degree - j) / c**(j + 1) for j in range(degree + 1))
    return 2 * c * (-c * high).exp() * polynomial / (g * (1 - (-2 * c * high).exp()))


def tails(points):
    x, eps, beta, decay, _, n = background(SELECTED["epsilon"])
    lo, hi = map(number, (points[0], points[-1]))
    a_max = (eps / 12).exp()
    kappa_total = sum(2 * b / (3 * nb) for b, nb in zip(beta, n))
    caps = {
        "tensor": (1 / a_max**4, arb(1)),
        "scalar": (x**2 * eps * decay, 1 / (a_max**4 * x**2 * eps)),
    }
    bounds = {
        "tensor": (lo**3 / (3 * sum(beta)), uv_bound(hi, 4, *caps["tensor"])),
        "scalar": (lo**3 / (3 * kappa_total), uv_bound(hi, 2, *caps["scalar"])),
    }
    return bounds, caps


def sign(value):
    if value > 0:
        return "outward"
    if value < 0:
        return "inward"
    return "unresolved"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def calculate(stage, workers):
    admissibility = positivity()
    settings = INPUTS["meshes"][stage - 1]
    points, grid = momentum_grid(settings["momentum_multiplier"])
    encoded = transfer_nodes(points, settings["bulk_cells"], workers)
    print(f"Computed {len(points)} new-warp outward-rounded momentum nodes.", flush=True)
    nodes = [[tuple(arb(item) for item in pair) for pair in row] for row in encoded]
    tensor_rows = panel_rows(points, nodes, 4, (0,))
    scalar_rows = panel_rows(points, nodes, 2, (1, 2))
    tails_by_channel, caps = tails(points)
    radius = input_number(INPUTS["radius"])
    tensor, = integrate(tensor_rows, radius, False, tails_by_channel["tensor"])
    scalar = integrate(scalar_rows, radius, False, tails_by_channel["scalar"])
    *_, (n0, n1) = background(SELECTED["epsilon"])
    s = n0 * n1
    tensor_force = -tensor / (9 * arb.pi()**2)
    data = {}
    for label, moment in zip(INPUTS["stiffnesses"], scalar):
        scalar_force = moment / (54 * arb.pi()**2 * s)
        force = tensor_force + scalar_force
        data[label] = {"scalar_moment": bounds_arb(moment), "scalar_F": bounds_arb(scalar_force),
                       "F": bounds_arb(force), "a_per_E": bounds_arb(radius * force),
                       "direction": sign(force)}
    directions = {case["direction"] for case in data.values()}
    disposition = "inconclusive" if "unresolved" in directions else (
        "certified_opposite_signs" if len(directions) == 2 else "certified_same_sign")
    return {
        "settings": settings | {"momentum_grid": grid, "momentum_nodes": len(nodes)},
        "runtime": {"python": platform.python_version(), "python_flint": flint.__version__,
                    "flint": flint.__FLINT_VERSION__, "machine": platform.machine(), "workers": workers},
        "input_sha256": sha(INPUT_PATH),
        "scope_sha256": sha(HERE / "SCOPE.md"),
        "scripts_sha256": {str(path.relative_to(HERE)): sha(path) for path in
                           [HERE / "certify_second_warp.py", *sorted((HERE / "upstream").glob("*.py"))]},
        "exact_dyadic_node_bounds_sha256": hashlib.sha256(json.dumps(encoded, separators=(",", ":")).encode()).hexdigest(),
        "parameters": SELECTED | {"stiffnesses": INPUTS["stiffnesses"], "radius": INPUTS["radius"]},
        "admissibility": admissibility,
        "high_k_comparison": {key: dict(zip(("f", "g"), map(bounds_arb, pair))) for key, pair in caps.items()},
        "omitted_moment_absolute_bounds": {
            key: dict(zip(("IR", "UV"), map(bounds_arb, pair))) for key, pair in tails_by_channel.items()},
        "common_tensor_moment": bounds_arb(tensor),
        "common_tensor_F": bounds_arb(tensor_force),
        "case_results": data,
        "disposition": disposition,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--preflight", action="store_true")
    parser.add_argument("--stage", choices=(1, 2, 3), type=int, default=1)
    parser.add_argument("--workers", choices=(1, 2, 3, 4), type=int, default=2)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    result = positivity() if args.preflight else calculate(args.stage, args.workers)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print("Background preflight passed." if args.preflight else result["disposition"], flush=True)


if __name__ == "__main__":
    main()
