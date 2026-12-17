"""Floating-point root estimates for comparison with the interval enclosures."""
import json

import numpy as np
from scipy.integrate import simpson, solve_ivp
from scipy.optimize import brentq
from scipy.special import spherical_jn

X = 1.4107196860610394
EPS = 0.01
DECAY = np.exp(-2 * X)
H0 = EPS * (2 * X - 1 + DECAY) / 12
H1 = EPS * ((2 * X + 1) * DECAY - 1) / 12


def estimate(cutoff, panels):
    k = np.linspace(0, cutoff, panels + 1)
    k2 = k**2
    def rhs(y, state):
        tensor, scalar = state.reshape(2, 2, 2, -1)
        decay = np.exp(-2 * X * y)
        a = np.exp(EPS * (1 - decay - y * (1 - DECAY)) / 12)
        phi2 = EPS * X**2 * decay
        return np.stack((tensor[1] / a**4, k2 * a**2 * tensor[0],
                         a**2 * phi2 * scalar[1],
                         (2 / (3 * a**2) + k2 / (a**4 * phi2)) * scalar[0])).ravel()
    initial = np.tile(np.eye(2)[None, :, :, None], (2, 1, 1, len(k)))
    sol = solve_ivp(rhs, (0, 1), initial.ravel(), method='DOP853', rtol=1e-11,
                    atol=1e-13, t_eval=[1.0])
    if not sol.success:
        raise ArithmeticError(sol.message)
    tensor, scalar = sol.y[:, -1].reshape(2, 2, 2, -1)
    window = np.ones_like(k)
    window[1:] = 3 * spherical_jn(1, 4 * k[1:]) / (4 * k[1:])
    def denominator(m, left, right):
        return m[1, 0] + left * m[1, 1] + right * (m[0, 0] + left * m[0, 1])
    def forces(beta):
        n0, n1 = 1 - 2 * beta * H0, 1 + 2 * beta * H1
        scale = n0 * n1
        t = np.zeros_like(k)
        t[1:] = k2[1:]**2 / denominator(tensor, beta*k2, beta*k2)[1:]
        spring0 = 2 * beta / (3 * n0) + 2 * k2 / (3 * X**2 * EPS)
        spring1 = 2 * beta / (3 * n1) + 2 * k2 / (3 * X**2 * EPS * DECAY)
        integrand = (k2 / denominator(scalar, spring0, spring1) - 6 * scale * t) / (54 * np.pi**2 * scale)
        return [simpson(integrand, x=k), simpson(integrand * window, x=k)]
    roots = [brentq(lambda b: forces(b)[i], 10, 100) for i in (0,1)]
    step = 1e-3
    slopes = {}
    for low in range(10,100):
        mid = low + 0.5
        below, above = forces(mid-step), forces(mid+step)
        slopes[str(mid)] = [(b-a)/(2*step) for a,b in zip(below,above)]
    return dict(cutoff=cutoff, panels=panels, central_root=roots[0], radius_four_root=roots[1],
                forces_at_beta_95=forces(95), midpoint_derivatives=slopes)

if __name__ == '__main__':
    print(json.dumps([estimate(36,3600),estimate(48,9600)],indent=2))
