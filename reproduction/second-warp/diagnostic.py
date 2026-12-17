#!/usr/bin/env python3
"""Independent floating-point left-loaded shooting and Simpson integration."""

import json
from fractions import Fraction
from pathlib import Path
import platform

import numpy as np
from scipy import __version__ as scipy_version
from scipy.integrate import simpson, solve_ivp
from scipy.special import spherical_jn

INPUTS = json.loads(Path(__file__).with_name("inputs.json").read_text())


def estimate(mesh):
    selected = INPUTS["selected_background"]
    x = float(selected["X"])
    eps = float(selected["epsilon"])
    beta = np.array([float(v) for v in selected["beta"]])
    es = np.exp(-2 * x)
    hp = eps * np.array([2 * x - 1 + es, (2 * x + 1) * es - 1]) / 12
    n = 1 + 2 * beta * hp * [-1, 1]
    stiffness = np.array([[float(Fraction(v)) for v in pair]
                          for pair in INPUTS["stiffnesses"].values()])
    k = np.linspace(0, mesh["momentum_cutoff"], mesh["panels"] + 1)
    k2 = k**2
    dphi_end_sq = x**2 * eps * np.array([1, es])
    springs = 2 * beta / (3 * n)
    scalar_loads = springs[None, :, None] + (
        2 / (stiffness * dphi_end_sq))[:, :, None] * k2[None, None, :]
    loads = np.concatenate(((beta[:, None] * k2)[None, :, :], scalar_loads), axis=0)
    initial = np.stack((np.ones_like(loads[:, 0, :]), loads[:, 0, :]), axis=1)

    def ode(y, state):
        val, flux = state.reshape(3, 2, -1).transpose(1, 0, 2)
        decay = np.exp(-2 * x * y)
        warp = np.exp(eps * (1 - decay - y * (1 - es)) / 12)
        dphi_sq = x**2 * eps * decay
        derivative_value = np.vstack((flux[0] / warp**4, flux[1:] * warp**2 * dphi_sq))
        derivative_flux = np.vstack((k2 * warp**2 * val[0],
                                    (2 / (3 * warp**2) + k2 / (warp**4 * dphi_sq)) * val[1:]))
        return np.stack((derivative_value, derivative_flux), axis=1).ravel()

    solved = solve_ivp(ode, (0, 1), initial.ravel(), t_eval=[1.0], method="DOP853",
                       rtol=float(mesh["relative_tolerance"]),
                       atol=float(mesh["absolute_tolerance"]))
    if not solved.success:
        raise ArithmeticError(solved.message)
    final_value, final_flux = solved.y[:, -1].reshape(3, 2, -1).transpose(1, 0, 2)
    denominator = final_flux + loads[:, 1, :] * final_value
    radius = float(Fraction(INPUTS["radius"]))
    window = np.ones_like(k)
    window[1:] = 3 * spherical_jn(1, radius * k[1:]) / (radius * k[1:])
    t = np.zeros_like(k)
    t[1:] = k2[1:]**2 / denominator[0, 1:]
    tensor_moment = simpson(t * window, x=k)
    scalar_moments = simpson(k2 * window / denominator[1:], x=k, axis=-1)
    tensor_force = -tensor_moment / (9 * np.pi**2)
    scalar_forces = scalar_moments / (54 * np.pi**2 * np.prod(n))
    return mesh | {
        "n": n.tolist(),
        "common_tensor_moment": tensor_moment,
        "common_tensor_F": tensor_force,
        "case_results": {
            label: {"scalar_moment": moment, "scalar_F": scalar_force,
                    "F": scalar_force + tensor_force, "a_per_E": radius * (scalar_force + tensor_force)}
            for label, moment, scalar_force in zip(INPUTS["stiffnesses"], scalar_moments, scalar_forces)
        },
        "rhs_evaluations": solved.nfev,
    }


if __name__ == "__main__":
    print(json.dumps({
        "method": "Independent original-variable shooting with DOP853, Bessel window and Simpson quadrature",
        "provenance": "Floating point convergence check, without interval arithmetic",
        "runtime": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy_version},
        "meshes": [estimate(mesh) for mesh in INPUTS["diagnostic_meshes"]],
    }, indent=2))
