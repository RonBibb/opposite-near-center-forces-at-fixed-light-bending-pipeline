"""Spherical lensing mass at R=2 for the common tensor response (floating point)."""
import numpy as np
from scipy.integrate import quad, simpson, solve_ivp
from scipy.special import spherical_jn

from crosscheck import X, eps, decay


def warp(y):
    return np.exp(eps * (1 - np.exp(-2 * X * y) - y * (1 - decay)) / 12)


def mass_ratio(cutoff, bins):
    radius, beta = 2.0, 100.0
    k = np.linspace(0, cutoff, bins + 1)

    def rhs(y, state):
        u, flux_over_k2 = state.reshape(2, -1)
        a = warp(y)
        return np.stack((k**2 * flux_over_k2 / a**4, a**2 * u)).ravel()

    # Propagating j/k^2 also gives the regular k=0 limit.
    initial = np.stack((np.ones_like(k), np.full_like(k, beta)))
    sol = solve_ivp(rhs, (0, 1), initial.ravel(), method="DOP853",
                    t_eval=[1.0], rtol=1e-11, atol=1e-13)
    if not sol.success:
        raise RuntimeError(sol.message)
    u, flux_over_k2 = sol.y[:, -1].reshape(2, -1)
    k2_green = 1 / (flux_over_k2 + beta * u)
    norm = 2 * beta + quad(lambda y: warp(y)**2, 0, 1)[0]
    derivative_integral = simpson(k * k2_green * spherical_jn(1, k * radius), x=k)
    return 2 * norm * radius**2 * derivative_integral / np.pi


if __name__ == "__main__":
    for cutoff, bins in [(36, 3600), (48, 9600)]:
        print(f"kmax={cutoff}, bins={bins}, M_lens(2)/E={mass_ratio(cutoff, bins):.12g}")
