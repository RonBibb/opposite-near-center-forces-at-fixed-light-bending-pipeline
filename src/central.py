#!/usr/bin/env python3
"""Solve the fixed two-endpoint response with positive transfer matrices.

Usage: python central.py [y_cells] [workers].
Requires mpmath 1.3.0. No original response implementation is imported.
"""
import concurrent.futures as cf
import json
import math
import os
import platform
import sys
import time

import mpmath
from mpmath import iv

iv.dps = 32
I = iv.mpf
X = I("1.4107196860610394")
EPS = I("0.01")
BETA = I(100)
D = I(100)
AMAX = iv.exp(EPS / 12)
E2 = iv.exp(-2 * X)
NLEFT = 1 - (2 * X - 1 + E2) / 6
NRIGHT = I(5) / 6 + (2 * X + 1) * E2 / 6
S = NLEFT * NRIGHT
ONE = I(1)
TWO = I(2)
POWERS = (4, 3, 2)
PANEL_SEGMENTS = [("0.02", "12", 599), ("12", "24", 120), ("24", "160", 272)]


def a_and_scalar_gradient_sq(y):
    e = iv.exp(-2 * X * y)
    return iv.exp(EPS * (1 - e - y * (1 - E2)) / 12), X**2 * EPS * e


def end_terms(scalar):
    if scalar:
        springs = [2 * BETA / (3 * n) for n in (NLEFT, NRIGHT)]
        masses = [2 / (D * X**2 * EPS), 2 / (D * X**2 * EPS * E2)]
        return springs, masses
    return [I(0), I(0)], [BETA, BETA]


def raw_coeffs(a, phip2, scalar):
    """Return inverse principal coefficient, fixed bulk potential, spectral weight."""
    if scalar:
        return a**2 * phip2, 2 / (3 * a**2), 1 / (a**4 * phip2)
    return a**-4, I(0), a**2


def coeffs(n):
    coefficients = []
    for j in range(n):
        left, right = I(j) / n, I(j + 1) / n
        span = I([left.a, right.b])
        bounds = a_and_scalar_gradient_sq(span)
        center = a_and_scalar_gradient_sq((left + right) / 2)
        coefficients.append([
            (raw_coeffs(*bounds, scalar), tuple(
                float(x.mid) for x in raw_coeffs(*center, scalar)))
            for scalar in (False, True)
        ])
    return coefficients


def constant_iv_step(alpha, beta, delta, u, j):
    x = iv.sqrt(alpha * beta) * delta
    plus = iv.exp(x)
    minus = 1 / plus
    c, s = (plus + minus) / TWO, (plus - minus) / TWO
    return c*u + iv.sqrt(alpha / beta)*s*j, iv.sqrt(beta / alpha)*s*u + c*j


def transfer_enclosure(k, table, scalar):
    # For positive k the first-order system is cooperative. Product comparison
    # works component by component for each exact momentum and each y cell.
    p = k**2
    springs, masses = end_terms(scalar)
    jl = springs[0] + p * masses[0]
    jr = springs[1] + p * masses[1]
    state = [(ONE, jl.a), (ONE, jl.b)]
    delta = ONE / len(table)
    for panel in table:
        alpha, q, w = panel[int(scalar)][0]
        v = q + p*w
        state[0] = constant_iv_step(alpha.a, v.a, delta, *state[0])
        state[1] = constant_iv_step(alpha.b, v.b, delta, *state[1])
    low = (1 / (state[1][1] + jr.b * state[1][0])).a
    high = (1 / (state[0][1] + jr.a * state[0][0])).b
    return I([low, high])


def transfer_midpoint(k, table, scalar):
    # An independent point estimate of the y evolution. The bracket above
    # certifies the sign even without assigning a convergence rate to this value.
    p = k*k
    springs, masses = end_terms(scalar)
    jl, jr = [float(c.mid) + p*float(m.mid) for c, m in zip(springs, masses)]
    u, j = 1.0, jl
    for panel in table:
        alpha, q, w = panel[int(scalar)][1]
        v = q + p*w
        x = math.sqrt(alpha*v)/len(table)
        c,s = math.cosh(x),math.sinh(x)
        u,j = c*u + math.sqrt(alpha/v)*s*j, math.sqrt(v/alpha)*s*u + c*j
    return 1/(j + jr*u)


def momentum_points():
    from fractions import Fraction
    out = []
    for lo, hi, count in PANEL_SEGMENTS:
        lo, hi = Fraction(lo), Fraction(hi)
        delta = (hi-lo)/count
        out.extend(lo + n*delta for n in range(count))
    grid = out + [hi]
    return [(value.numerator, value.denominator) for value in grid]


def run_block(assignment):
    rows, y_cells = assignment
    table = coeffs(y_cells)
    output = []
    for numerator, denominator in rows:
        k = I(numerator)/denominator
        early = [transfer_enclosure(k, table, s) for s in (False, True)]
        # Serialize via exact mpf tuples. Decimal text of interval endpoints
        # would require a separate rounding analysis on handoff.
        data = [x._mpi_ for x in early]
        point = [transfer_midpoint(float(k.mid), table, s) for s in (False, True)]
        output.append((data, point))
    return output


def ultraviolet_bound(hi, m, scalar):
    # j(1) >= G*k*sinh(c*k) by comparison with constant global lower
    # coefficients and initial data [1,0]. Ignoring the other positive
    # right endpoint term is conservative.
    if scalar:
        qmin = 1/(AMAX**4 * X**2 * EPS)
        amin = X**2 * EPS * E2
    else:
        qmin = ONE
        amin = AMAX**-4
    c = iv.sqrt(qmin * amin)
    g = qmin / c
    n = m - 1
    tail_poly = sum(I(math.factorial(n)) / math.factorial(n-j) *
                    hi**(n-j)/c**(j+1) for j in range(n+1))
    return 2 * iv.exp(-c*hi) * tail_poly / (g*(1-iv.exp(-2*c*hi)))


def certified_intervals(grid, entries):
    from fractions import Fraction
    k0 = I(grid[0][0])/grid[0][1]
    hi = I(grid[-1][0])/grid[-1][1]
    table = coeffs(24)
    scalar_at_zero = transfer_enclosure(I(0), table, True)
    moments = {}
    for power in POWERS:
        channel = int(power == 2)  # scalar only for k^2 R_S
        lower, upper = I(0), I(0)
        estimates = []
        for idx, ((anum, aden), (bnum, bden)) in enumerate(zip(grid[:-1], grid[1:])):
            lo, up = I(anum)/aden, I(bnum)/bden
            weight = (up**(power+1)-lo**(power+1))/(power+1)
            gl = iv.make_mpf(entries[idx][0][channel])
            gr = iv.make_mpf(entries[idx+1][0][channel])
            lower += weight * gr.a
            upper += weight * gl.b
            va, vb = entries[idx][1][channel], entries[idx+1][1][channel]
            left, right = float(Fraction(anum, aden)), float(Fraction(bnum, bden))
            estimates.append((right-left)/2*(left**power * va + right**power * vb))
        if channel:
            infrared = scalar_at_zero.b*k0**3/3
        else:
            infrared = k0**(power-1)/((power-1)*2*BETA)
        ultraviolet = ultraviolet_bound(hi, power, bool(channel))
        interval = I([lower.a, (upper+infrared+ultraviolet).b])
        # Bare low-k contributions use the appropriate finite endpoint limit.
        first = float(k0.mid)
        estimate = math.fsum(estimates)
        if channel:
            estimate += first**3/3 * float(scalar_at_zero.mid)
        else:
            estimate += first**(power-1)/((power-1)*201.0)
        moments[power] = (interval, estimate, infrared, ultraviolet)
    return moments


def shown(x):
    # Strings preserve the two mpmath endpoints; float display values below
    # are clearly labeled midpoint estimates.
    return str(x)


def main():
    start = time.monotonic()
    n = int(sys.argv[1]) if len(sys.argv)>1 else 32
    allowed = sorted(os.sched_getaffinity(0))
    count = int(sys.argv[2]) if len(sys.argv)>2 else min(len(allowed), 12)
    grid = momentum_points()
    chunksize = math.ceil(len(grid)/count)
    blocks = [grid[i:i+chunksize] for i in range(0,len(grid),chunksize)]
    with cf.ProcessPoolExecutor(max_workers=count) as pool:
        runs = list(pool.map(run_block, ((block,n) for block in blocks)))
    result = certified_intervals(grid, [row for block in runs for row in block])
    tensor, lens, scalar = (result[i][0] for i in POWERS)
    f = 6*S*tensor-scalar
    coefficient = f/(108*iv.pi**2*S)
    slope = lens/(4*iv.pi)
    controls = {
        "tensor_moment_strictly_positive": bool(tensor.a>0),
        "scalar_moment_strictly_positive": bool(scalar.a>0),
        "outward_central_timelike": bool(coefficient.b<0),
        "inward_null_slope": bool(slope.a>0),
    }
    fields = ("tensor_force", "tensor_lensing", "scalar_force")
    print(json.dumps({
       "status": "PASS" if all(controls.values()) else "UNRESOLVED",
       "controls": controls, "platform": platform.platform(), "python": platform.python_version(),
       "mpmath": mpmath.__version__, "affinity": allowed, "processes": count, "y_cells": n,
       "momentum_grid": PANEL_SEGMENTS, "number_grid_points": len(grid),
       "moments": {name: {"interval": shown(result[m][0]), "trapezoid": result[m][1],
                           "infrared_bound": shown(result[m][2]), "ultraviolet_bound": shown(result[m][3])}
                   for name,m in zip(fields,POWERS)},
       "s": shown(S), "central_force_difference": shown(f), "Phi2_per_energy": shown(coefficient),
       "outward_acceleration_per_energy_per_radius": shown(-2*coefficient),
       "inward_lensing_slope_per_energy": shown(slope),
       "elapsed_seconds": time.monotonic()-start,
    },indent=2))
    return 0 if all(controls.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
