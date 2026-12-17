"""Certify the saturated central force and its beta derivative for Paper G."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import hashlib
import json
import multiprocessing
from pathlib import Path
import sys

import flint
from flint import arb

from inherited_convex_stiffness import (
    E2, EPS, PRECISION, X, X_TEXT, bounds_arb, momentum_grid, number,
    panel_coefficients, positive_transfer, ultraviolet_bound,
)

DECAY_LEFT = EPS * (2 * X - 1 + E2) / 6
DECAY_RIGHT = EPS * (1 - (2 * X + 1) * E2) / 6
FORCE_FACTOR = 54 * arb.pi()**2
BETA_POINTS = tuple(map(Fraction, (
    '10', '41.20', '41.24', '41.25', '41.26', '41.27', '41.28', '41.29',
    '41.30', '41.31', '41.32', '41.35', '41.40', '100',
)))


def transfer_block(assignment):
    points, cells = assignment
    coefficients = panel_coefficients(cells)
    width = arb(1) / cells
    return [
        [[[tuple(map(int, endpoint.man_exp())) for endpoint in entry]
          for entry in positive_transfer(sector, number(point)**2, width)]
         for sector in coefficients]
        for point in points
    ]


def matrix_nodes(points, cells, workers):
    size = (len(points) + 4 * workers - 1) // (4 * workers)
    blocks = [(points[i:i + size], cells) for i in range(0, len(points), size)]
    if workers == 1:
        rows = [row for block in map(transfer_block, blocks) for row in block]
    else:
        with ProcessPoolExecutor(
            max_workers=workers, mp_context=multiprocessing.get_context('spawn')
        ) as pool:
            rows = [row for block in pool.map(transfer_block, blocks) for row in block]
    result = [
        tuple(tuple(tuple(arb(tuple(endpoint)) for endpoint in entry) for entry in sector)
              for sector in row)
        for row in rows
    ]
    print(f'Computed {len(result)} transfer pairs on {cells} bulk cells.', flush=True)
    return result


def normal_factors(beta):
    left, right = 1 - DECAY_LEFT * beta, 1 - DECAY_RIGHT * beta
    if not (left > 0 and right > 0):
        raise ArithmeticError('nonpositive endpoint normal factor')
    return left, right


def normalized_denominator(matrix, beta, normal_left, normal_right):
    a, b, c, d = matrix
    load = 2 * beta / 3
    return (c * normal_left * normal_right + d * load * normal_right
            + a * load * normal_left + b * load**2)


def denominator(matrix, equal_load):
    a, b, c, d = matrix
    return c + equal_load * (a + d + equal_load * b)


def inverse_bounds(den_lo, den_hi):
    if not (0 < den_lo <= den_hi):
        raise ArithmeticError('invalid response denominator endpoints')
    return (1 / den_hi).lower(), (1 / den_lo).upper()


def point_force(points, nodes, beta_input):
    beta = number(beta_input)
    normal_left, normal_right = normal_factors(beta)
    bound_lo, bound_hi = arb(0), arb(0)
    last_nodes = None
    for point, (tensor, scalar) in zip(points, nodes, strict=True):
        tensor_load = beta * number(point)**2
        tensor_node = inverse_bounds(*(denominator(entries, tensor_load)
                                       for entries in zip(*tensor)))
        scalar_node = inverse_bounds(*(
            normalized_denominator(entries, beta, normal_left, normal_right)
            for entries in zip(*scalar)
        ))
        if last_nodes is not None:
            prev_k, prev_t, prev_s = last_nodes
            cubic = number((point**3 - prev_k**3) / 3)
            quintic = number((point**5 - prev_k**5) / 5)
            bound_lo += cubic * scalar_node[0] - 6 * quintic * prev_t[1]
            bound_hi += cubic * prev_s[1] - 6 * quintic * tensor_node[0]
        last_nodes = point, tensor_node, scalar_node
    s = normal_left * normal_right
    ir_t, ir_s, uv_t, uv_s = tails(points, beta, normal_left, normal_right)
    lower = (bound_lo - 6 * (ir_t + uv_t)).lower()
    upper = (bound_hi + (ir_s + uv_s) / s).upper()
    return (lower.union(upper) / FORCE_FACTOR)


def tails(points, beta, normal_left, normal_right):
    """Tails for integral k^4 G_T and k^2 R_S before scalar normalization."""
    k_min = number(points[0])
    k_max = number(points[-1])
    kappa_sum = 2 * beta * (1 / normal_left + 1 / normal_right) / 3
    return (k_min**3 / (6 * beta), k_min**3 / (3 * kappa_sum),
            ultraviolet_bound(k_max, 4, False), ultraviolet_bound(k_max, 2, True))


def slabs(points, nodes):
    """Bound all transfer entries throughout a momentum panel by its end nodes."""
    for i, (left, right) in enumerate(zip(points, points[1:])):
        entries = tuple(
            tuple(l[0].union(r[1]) for l, r in zip(left_sector, right_sector))
            for left_sector, right_sector in zip(nodes[i], nodes[i + 1])
        )
        k2 = number(left**2).union(number(right**2))
        cubic = number((right**3 - left**3) / 3)
        quintic = number((right**5 - left**5) / 5)
        tensor, scalar = entries
        a, b, c, d = scalar
        scalar_linear = 2 * (a + d) / 3 - (DECAY_LEFT + DECAY_RIGHT) * c
        scalar_quadratic = (4 * b / 9 + DECAY_LEFT * DECAY_RIGHT * c
                            - 2 * (DECAY_LEFT * a + DECAY_RIGHT * d) / 3)
        yield tensor, scalar, k2, cubic, quintic, scalar_linear, scalar_quadratic


def inverse_square(positive):
    return (1 / positive.upper()**2).union(1 / positive.lower()**2)


def force_derivative(points, panels, lower, upper):
    beta = number(lower).union(number(upper))
    n0, n1 = normal_factors(beta)
    force = arb(0)
    for tensor, scalar, k2, cubic, quintic, scalar_linear, scalar_quadratic in panels:
        load = beta * k2
        ht = denominator(tensor, load)
        hs = normalized_denominator(scalar, beta, n0, n1)
        if not (ht > 0 and hs > 0):
            raise ArithmeticError('nonpositive panel denominator')
        a, b, _, d = tensor
        dht = k2 * (a + d + 2 * load * b)
        dhs = scalar_linear + 2 * beta * scalar_quadratic
        force += 6 * quintic * dht * inverse_square(ht) - cubic * dhs * inverse_square(hs)
    ir_t, ir_s, uv_t, uv_s = tails(points, beta, n0, n1)
    scalar_factor = (DECAY_LEFT / n0 + DECAY_RIGHT / n1
                     + (1 / n0 + 1 / n1) / beta) / (n0 * n1)
    tail_cap = 12 * (ir_t + uv_t) / beta + (ir_s + uv_s) * scalar_factor
    return (force + arb(0, tail_cap.upper())) / FORCE_FACTOR


def derivative_cover(points, nodes):
    panels = list(slabs(points, nodes))
    boxes = []
    pending = [(Fraction(i), Fraction(i + 1)) for i in reversed(range(10, 100))]
    while pending:
        lo, hi = pending.pop()
        bound = force_derivative(points, panels, lo, hi)
        if bound > 0:
            boxes.append({'beta': [str(lo), str(hi)], 'derivative': bounds_arb(bound)})
        elif hi - lo > Fraction(1, 32):
            mid = (lo + hi) / 2
            pending.extend(((mid, hi), (lo, mid)))
        else:
            raise ArithmeticError(f'derivative sign unresolved on [{lo},{hi}]: {bound}')
    return boxes


def source_hashes():
    folder = Path(__file__).resolve().parent
    return {name: hashlib.sha256((folder / name).read_bytes()).hexdigest()
            for name in ('certify_onset.py', 'inherited_convex_stiffness.py')}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--point-cells', type=int, default=4096)
    parser.add_argument('--point-grid', type=int, default=8)
    parser.add_argument('--derivative-cells', type=int, default=256)
    parser.add_argument('--derivative-grid', type=int, default=1)
    parser.add_argument('--workers', type=int, default=6)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    if min(args.point_cells, args.point_grid, args.derivative_cells,
           args.derivative_grid, args.workers) < 1:
        parser.error('mesh sizes and worker count must be positive')
    if args.output.exists():
        parser.error('output already exists')
    derivative_points, derivative_grid = momentum_grid(args.derivative_grid)
    derivative_nodes = matrix_nodes(derivative_points, args.derivative_cells, args.workers)
    derivative = derivative_cover(derivative_points, derivative_nodes)
    print(f'Enclosed a positive derivative on {len(derivative)} beta boxes.', flush=True)
    points, point_grid = momentum_grid(args.point_grid)
    if (points, args.point_cells) == (derivative_points, args.derivative_cells):
        nodes = derivative_nodes
    else:
        nodes = matrix_nodes(points, args.point_cells, args.workers)
    endpoint_forces = []
    for beta in BETA_POINTS:
        force = bounds_arb(point_force(points, nodes, beta))
        endpoint_forces.append({'beta': str(beta), 'force': force})
        print(f'{beta}: {force}', flush=True)
    data = {
        'schema': 1,
        'model': {'X': X_TEXT, 'epsilon': '0.01', 'beta_domain': ['10', '100'],
                  'scalar_reciprocal_stiffnesses': ['0', '0'],
                  'observable': 'central limit of outward-positive a_R^(1)/(E R)'},
        'runtime': {'python': sys.version.split()[0], 'python_flint': flint.__version__,
                    'flint': flint.__FLINT_VERSION__, 'precision_bits': PRECISION},
        'sources': source_hashes(),
        'mesh': {'derivative_cells': args.derivative_cells, 'derivative_grid': derivative_grid,
                 'point_cells': args.point_cells, 'point_grid': point_grid},
        'derivative': derivative,
        'endpoint_forces': endpoint_forces,
    }
    with args.output.open('x') as stream:
        json.dump(data, stream, indent=2)
        stream.write('\n')


if __name__ == '__main__':
    main()
