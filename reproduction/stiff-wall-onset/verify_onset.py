"""Validate source hashes, the beta cover, and root arithmetic without FLINT."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


EXPECTED_MODEL = {
    'X': '1.4107196860610394', 'epsilon': '0.01', 'beta_domain': ['10', '100'],
    'scalar_reciprocal_stiffnesses': ['0', '0'],
    'observable': 'central limit of outward-positive a_R^(1)/(E R)',
}
EXPECTED_SOURCES = {'certify_onset.py', 'inherited_convex_stiffness.py'}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def interval(bounds):
    lo, hi = (Fraction(bounds[key]) for key in ('lower', 'upper'))
    require(lo <= hi, 'reversed interval')
    return lo, hi


def read(path):
    return json.loads(path.read_text())


def decimal_enclosure(lo, hi, digits):
    multiplier = 10**digits
    left = (lo * multiplier).__floor__()
    right = (hi * multiplier).__ceil__()
    return [f'{endpoint // multiplier}.{endpoint % multiplier:0{digits}}'
            for endpoint in (left, right)]


def verify(data, folder):
    require(data['schema'] == 1 and data['model'] == EXPECTED_MODEL, 'unexpected model')
    require(set(data['sources']) == EXPECTED_SOURCES, 'unexpected source list')
    for name, digest in data['sources'].items():
        actual = sha256((folder / name).read_bytes()).hexdigest()
        require(actual == digest, f'source checksum mismatch for {name}')
    begin, end = map(Fraction, data['model']['beta_domain'])
    last = begin
    derivative = []
    for row in data['derivative']:
        lo, hi = map(Fraction, row['beta'])
        assert_min, assert_max = interval(row['derivative'])
        require(last == lo < hi <= end, 'gap or overlap in beta cover')
        require(assert_min > 0, 'nonpositive lower derivative bound')
        derivative.append((lo, hi, assert_min, assert_max))
        last = hi
    require(last == end, 'beta cover does not span the domain')

    forces = []
    for row in data['endpoint_forces']:
        beta = Fraction(row['beta'])
        require(begin <= beta <= end and (not forces or forces[-1][0] < beta),
                'invalid endpoint-force abscissa')
        forces.append((beta, *interval(row['force'])))
    require(bool(forces), 'missing endpoint-force data')
    require(forces[0][0] == begin and forces[0][2] < 0, 'missing strict beta=10 sign')
    require(forces[-1][0] == end and forces[-1][1] > 0, 'missing strict beta=100 sign')
    left = max(beta for beta, _, hi in forces if hi < 0)
    right = min(beta for beta, lo, _ in forces if lo > 0)
    require(left < right, 'strict signs conflict')
    relevant = [row for row in derivative if row[1] >= left and row[0] <= right]
    d_min = min(row[2] for row in relevant)
    d_max = max(row[3] for row in relevant)
    enclosure_lo, enclosure_hi = left, right
    for beta, lo, hi in forces:
        if left <= beta <= right:
            estimates = [beta - force / slope for force in (lo, hi)
                         for slope in (d_min, d_max)]
            enclosure_lo = max(enclosure_lo, min(estimates))
            enclosure_hi = min(enclosure_hi, max(estimates))
    require(enclosure_lo <= enclosure_hi, 'mean-value enclosures conflict')
    minimum_row = min(data['derivative'], key=lambda row: Fraction(row['derivative']['lower']))
    return {
        'strict_signed_bracket': decimal_enclosure(left, right, 4),
        'root_enclosure': decimal_enclosure(enclosure_lo, enclosure_hi, 4),
        'derivative_boxes': len(derivative),
        'minimum_derivative_lower_bound': minimum_row['derivative']['lower'],
    }, derivative, forces


def verify_diagnostic(summary, derivative, forces, data):
    left, right = map(Fraction, summary['root_enclosure'])
    forces_by_beta = {beta: (lo, hi) for beta, lo, hi in forces}
    require(len(data) == 2 and data[0]['panels'] < data[1]['panels'],
            'missing separate diagnostic meshes')
    for mesh in data:
        require(left <= Fraction(mesh['estimated_root']) <= right,
                'diagnostic root outside certified interval')
        require(set(mesh['forces_at_beta']) == {'10', '41.28', '100'},
                'incorrect force diagnostic coverage')
        for point, force in mesh['forces_at_beta'].items():
            lo, hi = forces_by_beta[Fraction(point)]
            require(lo <= Fraction(force) <= hi, f'diagnostic force outside interval at {point}')
        slopes = mesh['midpoint_derivatives']
        require(set(map(Fraction, slopes)) == {Fraction(2 * k + 1, 2) for k in range(10, 100)},
                'incorrect derivative diagnostic coverage')
        for point, rate in slopes.items():
            beta = Fraction(point)
            for lo, hi, dl, dh in derivative:
                if lo <= beta <= hi:
                    require(dl <= Fraction(rate) <= dh,
                            f'diagnostic derivative outside interval at {point}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate', type=Path)
    parser.add_argument('--replay', type=Path)
    parser.add_argument('--diagnostic', type=Path)
    args = parser.parse_args()
    archived = read(args.certificate)
    folder = Path(__file__).resolve().parent
    summary, derivative, forces = verify(archived, folder)
    if args.replay:
        replay = read(args.replay)
        verify(replay, folder)
        for key in ('model', 'sources', 'mesh', 'derivative', 'endpoint_forces'):
            require(archived[key] == replay[key], f'replay mismatch in {key}')
    if args.diagnostic:
        verify_diagnostic(summary, derivative, forces, read(args.diagnostic))
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
