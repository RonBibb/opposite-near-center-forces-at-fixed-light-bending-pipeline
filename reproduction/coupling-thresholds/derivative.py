"""Enclose dF/dbeta on closed coupling boxes at fixed D0=D1=3."""
import argparse
import json
from pathlib import Path
from flint import arb
from inherited_convex_stiffness import (
    X, EPS, E2, momentum_grid, number, panel_coefficients, positive_transfer,
    bounds_arb, ultraviolet_bound,
)

C0 = -EPS * (2*X - 1 + E2) / 6
C1 = EPS * ((2*X + 1)*E2 - 1) / 6
W0 = 1 / (X**2 * EPS)
W1 = W0 / E2


def panel_data(cells):
    points, _ = momentum_grid(1)
    points = [p for p in points if p<=96]
    matrices = panel_coefficients(cells)
    width = arb(1) / cells
    previous = None
    rows = []
    for k in points:
        right = number(k)
        node = [positive_transfer(m, right**2, width) for m in matrices]
        if previous is not None:
            # Each fundamental entry increases in k^2 by cooperative comparison.
            channels = [[lo[0].union(hi[1]) for lo, hi in zip(a,b)]
                        for a,b in zip(previous,node)]
            k_slab = left.union(right)
            cubic = number((k**3 - prev_k**3)/3)
            quintic = number((k**5 - prev_k**5)/5)
            mid = 2 * (left + right)
            window_mid = 3*(mid.sin() - mid*mid.cos())/mid**3
            # |W'| <= 3/8 and argument 4k varies by <=2 panel widths.
            window = window_mid + arb(0,(3*(right-left)/4).upper())
            rows.append((channels, k_slab**2, cubic, quintic, window))
        previous, left, prev_k = node, right, k
    return rows, number(points[0]), number(points[-1])


def response_gradient(matrix, l0, l1, grad0, grad1):
    a,b,c,d = matrix
    # The transfer entries are nonnegative by cooperative comparison.
    assert l0 > 0 and l1 > 0
    lower = [max(arb(0), entry.lower()) for entry in matrix]
    a0,b0,c0,d0 = lower
    # The denominator is increasing in all six positive inputs.
    den_lo = c0 + d0*l0.lower() + a0*l1.lower() + b0*l0.lower()*l1.lower()
    den_hi = c.upper()+d.upper()*l0.upper()+a.upper()*l1.upper()+b.upper()*l0.upper()*l1.upper()
    assert den_lo > 0
    value = (1/den_hi).union(1/den_lo)
    derivative_den = grad0*(d+b*l1) + grad1*(a+b*l0)
    return value, -(value**2)*derivative_den


def enclose(rows, kmin, kmax, low, high):
    beta = arb(low).union(arb(high))
    n0, n1 = 1 + C0*beta, 1 + C1*beta
    s = n0*n1
    ds_over_s = C0/n0 + C1/n1
    assert n0>0 and n1>0 and s>0
    springs = 2*beta/(3*n0), 2*beta/(3*n1)
    grads = 2/(3*n0**2), 2/(3*n1**2)
    center, four = arb(0), arb(0)
    for (tensor, scalar), k2, cubic, quintic, window in rows:
        _, dt = response_gradient(tensor, beta*k2,beta*k2,k2,k2)
        rs, drs = response_gradient(scalar, springs[0]+2*W0*k2/3,
                                    springs[1]+2*W1*k2/3,*grads)
        scalar_panel = (drs-rs*ds_over_s)/s*cubic
        tensor_panel = -6*dt*quintic
        center += scalar_panel + tensor_panel
        four += window*scalar_panel + window*tensor_panel
    # For either channel dlog(den) <= sum_b L_b'/L_b by positivity.
    # G_T <= 1/(2 beta k^2), R_S <= 1/(kappa0+kappa1).
    # |W|<=1. Use the same absolute bound on both tails for each radius.
    scalar_tail = kmin**3/(3*sum(springs)) + ultraviolet_bound(kmax,2,True)
    tensor_tail = kmin**3/(6*low) + ultraviolet_bound(kmax,4,False)
    scalar_factor = (abs(ds_over_s) + (1/n0 + 1/n1)/low)/s
    tail = arb(0,(scalar_tail*scalar_factor + 12*tensor_tail/low).upper())
    return [bounds_arb((v+tail)/(54*arb.pi()**2)) for v in (center,four)]


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cells',type=int,default=256)
    parser.add_argument('--output',type=Path,required=True)
    opt=parser.parse_args()
    if opt.cells < 1:
        parser.error('cells must be positive')
    rows,kmin,kmax = panel_data(opt.cells)
    boxes=[]
    for lo in range(10,100):
        v=enclose(rows,kmin,kmax,lo,lo+1)
        boxes.append(dict(low=lo,high=lo+1,center=v[0],four=v[1]))
    with opt.output.open('x') as stream:
        json.dump(dict(cells=opt.cells,boxes=boxes),stream,indent=2)
