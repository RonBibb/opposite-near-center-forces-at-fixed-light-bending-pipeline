"""Independent floating-point ODE and quadrature check of the saturated onset."""

import json

import numpy as np
from scipy.integrate import simpson, solve_ivp
from scipy.optimize import brentq

X = 1.4107196860610394
EPS = 0.01
END_DECAY = np.exp(-2 * X)
CENTRAL_FACTOR = 54 * np.pi**2


def estimate(cutoff, panels):
    k = np.linspace(0, cutoff, panels + 1)
    k_squared = k**2

    def rhs(y, state):
        tensor, scalar = state.reshape(2, 2, 2, -1)
        decay = np.exp(-2 * X * y)
        a = np.exp(EPS * (1 - decay - y * (1 - END_DECAY)) / 12)
        phi_prime_squared = EPS * X**2 * decay
        return np.stack((
            tensor[1] / a**4,
            k_squared * a**2 * tensor[0],
            a**2 * phi_prime_squared * scalar[1],
            (2 / (3 * a**2) + k_squared / (a**4 * phi_prime_squared)) * scalar[0],
        )).ravel()

    initial = np.tile(np.eye(2)[None, :, :, None], (2, 1, 1, len(k)))
    ode = solve_ivp(rhs, (0, 1), initial.ravel(), method='DOP853',
                    rtol=1e-11, atol=1e-13, t_eval=[1.0])
    if not ode.success:
        raise ArithmeticError(ode.message)
    tensor, scalar = ode.y[:, -1].reshape(2, 2, 2, -1)
    h_left = EPS * (2 * X - 1 + END_DECAY) / 12
    h_right = EPS * ((2 * X + 1) * END_DECAY - 1) / 12

    def inverse_response(matrix, left_load, right_load):
        return (matrix[1, 0] + matrix[1, 1] * left_load + matrix[0, 0] * right_load
                + matrix[0, 1] * left_load * right_load)

    def force(beta):
        n0, n1 = 1 - 2 * beta * h_left, 1 + 2 * beta * h_right
        tensor_load = beta * k_squared
        scalar_load_left, scalar_load_right = 2 * beta / (3 * n0), 2 * beta / (3 * n1)
        tensor_integrand = np.zeros_like(k)
        tensor_integrand[1:] = (k_squared[1:]**2
                                 / inverse_response(tensor, tensor_load, tensor_load)[1:])
        scalar_integrand = k_squared / (
            n0 * n1 * inverse_response(scalar, scalar_load_left, scalar_load_right)
        )
        return float(simpson(scalar_integrand - 6 * tensor_integrand, x=k) / CENTRAL_FACTOR)

    beta_root = brentq(force, 10, 100, xtol=1e-12)
    step = 1e-3
    midpoint_derivatives = {}
    for lower in range(10, 100):
        mid = lower + 0.5
        midpoint_derivatives[str(mid)] = (force(mid + step) - force(mid - step)) / (2 * step)
    return {
        'cutoff': cutoff, 'panels': panels, 'estimated_root': beta_root,
        'forces_at_beta': {str(beta): force(beta) for beta in (10, 41.28, 100)},
        'midpoint_derivatives': midpoint_derivatives,
    }


if __name__ == '__main__':
    print(json.dumps([estimate(48, 2400), estimate(72, 7200)], indent=2))
