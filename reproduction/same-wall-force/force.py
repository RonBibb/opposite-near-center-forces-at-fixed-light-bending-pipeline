"""Diagonal wall-0 real-space force from the benchmark in Paper G, Sec. 10."""
import os

for variable in (
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
):
    os.environ[variable] = "1"

import argparse
import csv
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from scipy.special import expn

X = 1.4107196860610394
EPSILON = 0.01
BETA = 100.0
END_DECAY = np.exp(-2 * X)
H0 = EPSILON * (2 * X - 1 + END_DECAY) / 12
H1 = EPSILON * ((2 * X + 1) * END_DECAY - 1) / 12
N_WALL = np.array([1 - 2 * BETA * H0, 1 + 2 * BETA * H1])
CASE_WALLS = {"soft": (3.0, 1 / 12), "stiff": (3.0, 3.0)}
OUTPUT = Path(__file__).resolve().parent


def bulk(y, sector):
    decay = np.exp(-2 * X * y)
    a = np.exp(EPSILON * (1 - decay - y * (1 - END_DECAY)) / 12)
    if sector == "tensor":
        return a**4, np.zeros_like(y), a**2
    scalar_gradient_squared = EPSILON * X**2 * decay
    return (1 / (a**2 * scalar_gradient_squared), 2 / (3 * a**2),
            1 / (a**4 * scalar_gradient_squared))


N = 2 * BETA + quad(lambda y: float(bulk(y, "tensor")[2]), 0, 1)[0]


def wall(sector, case):
    if sector == "tensor":
        return np.zeros(2), np.full(2, BETA)
    springs = 2 * BETA / (3 * N_WALL)
    inertias = 2 * bulk(np.array([0, 1]), "scalar")[2] / CASE_WALLS[case]
    return springs, inertias


def total_weight(sector):
    if sector == "tensor":
        return 4 * N / 3 * (1 / BETA - 1 / N)
    return 2 * N / (9 * N_WALL[0]**2) * (
        3 * N_WALL[0]**2 / (2 * N) + 3 * H0 * N_WALL[0]
    )


def spectral_weight(sector, mass_squared, left_trace_squared):
    if sector == "tensor":
        return 4 * N / 3 * left_trace_squared
    return 2 * N / (9 * N_WALL[0]**2) * left_trace_squared / mass_squared


def finite_elements(sector, case, cells, modes):
    """Linear Galerkin elements with consistent bulk mass and exact atoms."""
    spring, inertia = wall(sector, case)
    width = 1 / cells
    dimension = cells + 1
    k_diagonal, b_diagonal = np.zeros(dimension), np.zeros(dimension)
    k_off, b_off = np.zeros(cells), np.zeros(cells)
    for coordinate in (0.5 - 0.5 / np.sqrt(3), 0.5 + 0.5 / np.sqrt(3)):
        a, q, w = bulk((np.arange(cells) + coordinate) * width, sector)
        left, right = 1 - coordinate, coordinate
        diff = a / (2 * width)
        k_diagonal[:-1] += diff + q * left**2 * (width / 2)
        k_diagonal[1:] += diff + q * right**2 * (width / 2)
        k_off += -diff + q * left * right * (width / 2)
        b_diagonal[:-1] += w * left**2 * (width / 2)
        b_diagonal[1:] += w * right**2 * (width / 2)
        b_off += w * left * right * (width / 2)
    k_diagonal[[0, -1]] += spring
    b_diagonal[[0, -1]] += inertia
    stiffness = diags([k_off, k_diagonal, k_off], [-1, 0, 1], format="csc")
    mass = diags([b_off, b_diagonal, b_off], [-1, 0, 1], format="csc")
    start = np.random.default_rng(24).normal(size=dimension)
    values, vectors = eigsh(
        stiffness, k=modes, M=mass, sigma=-0.01, which="LM", tol=1e-12, v0=start,
    )
    order = np.argsort(values)
    return values[order], vectors[0, order] ** 2


def shoot(sector, case, mass_squared, tolerance, normalize=False):
    """Left endpoint shooting with kinetic trace contributions at both walls."""
    spring, inertia = wall(sector, case)
    initial = [1.0, spring[0] - mass_squared * inertia[0]]

    def rhs(y, state):
        value, flux = state[:2]
        a, q, w = bulk(y, sector)
        derivative = [flux / a, (q - mass_squared * w) * value]
        if normalize:
            derivative.append(w * value**2)
        return derivative

    if normalize:
        initial.append(0.0)
    solution = solve_ivp(
        rhs, (0.0, 1.0), initial, method="DOP853", t_eval=[1.0],
        rtol=tolerance, atol=tolerance / 8,
    )
    if not solution.success:
        raise ArithmeticError(solution.message)
    value, flux = solution.y[:2, -1]
    if normalize:
        norm_squared = inertia[0] + inertia[1] * value**2 + solution.y[2, -1]
        return 1 / norm_squared
    return flux + (spring[1] - mass_squared * inertia[1]) * value


def shooting_modes(sector, case, seeds, copies, tolerance):
    masses, weights = [], []
    first = int(sector == "tensor")
    selected = range(first, min(copies, len(seeds) - 1))
    for index in selected:
        low = (seeds[index - 1] + seeds[index]) / 2 if index else 0.0
        high = (seeds[index] + seeds[index + 1]) / 2
        squared = brentq(
            lambda value: shoot(sector, case, value, tolerance),
            low, high, xtol=5e-15, rtol=1e-14,
        )
        trace_squared = shoot(sector, case, squared, tolerance, normalize=True)
        masses.append(np.sqrt(squared))
        weights.append(spectral_weight(sector, squared, trace_squared))
    return np.array(masses), np.array(weights)


def direct_diagonal(sector, case, k):
    """Direct spacelike resolvent from the right homogeneous boundary."""
    spring, inertia = wall(sector, case)
    right_impedance = spring[1] + k**2 * inertia[1]

    def rhs(y, state):
        a, q, w = bulk(y, sector)
        impedance = state[0]
        return [-q - k**2 * w + impedance**2 / a]

    answer = solve_ivp(
        rhs, (1, 0), [right_impedance], method="Radau", t_eval=[0.0],
        rtol=3e-11, atol=1e-13,
    )
    if not answer.success:
        raise ArithmeticError(answer.message)
    return 1 / (answer.y[0, -1] + spring[0] + k**2 * inertia[0])


def yukawa_force(x):
    """Unit-amplitude Yukawa force ratio with an overflow-safe exponential."""
    return (1 + x) * np.exp(-x)


def compute(elements, mode_count, shoots, tolerance):
    radii = np.unique(np.r_[np.geomspace(1e-4, 300, 360),
                            [0.001, 0.01, 0.1, 0.2, 0.5, 1, 2, 4, 5, 8,
                             10, 15, 20, 30, 50, 75, 100, 150, 200]])
    results = {}
    rows = []
    force_rows = {"r_over_L": radii}
    for case in CASE_WALLS:
        totals = np.ones(len(radii))
        tails = np.zeros(len(radii))
        tail_estimates = np.zeros(len(radii))
        universal_tails = np.zeros(len(radii))
        comparison_totals = np.ones(len(radii))
        results[case] = {}
        for sector in ("tensor", "scalar"):
            if (sector, case) == ("tensor", "stiff"):
                modes = results["soft"][sector]["modes"]
                comparison = results["soft"][sector]["comparison"]
                low_mode_masses = modes[:, 0]
                force_weights = modes[:, 1]
            else:
                squared, trace = finite_elements(sector, case, elements, mode_count)
                assert np.all(np.diff(squared) > 0)
                first = int(sector == "tensor")
                if first:
                    assert abs(squared[0]) < 1e-7
                comparison = np.column_stack((
                    np.sqrt(squared[first:]),
                    spectral_weight(sector, squared[first:], trace[first:]),
                ))
                low_mode_masses, force_weights = comparison.T.copy()
                low_mode_fit = shooting_modes(sector, case, squared, shoots, tolerance)
                count = len(low_mode_fit[0])
                low_mode_masses[:count], force_weights[:count] = low_mode_fit
                modes = np.column_stack((low_mode_masses, force_weights))
            residual_weight = total_weight(sector) - float(np.sum(force_weights))
            if residual_weight < 0:
                raise ArithmeticError(f"Negative residual weight {residual_weight}")
            first_omitted_lower = np.sqrt(((mode_count - 1) * np.pi) ** 2 - 0.01)
            individual = yukawa_force(radii[:, None] * low_mode_masses) @ force_weights
            totals += individual
            tails += residual_weight * yukawa_force(radii * first_omitted_lower)
            # At high radial order, the tensor and scalar amplitudes fall
            # as m^(-2) and m^(-4), respectively. Continue these envelopes
            # as densities beyond the last cell center and use the exact
            # total amplitude to set their normalization. These are
            # numerical estimates only, especially at the smallest radii.
            effective_edge = low_mode_masses[-1] + (
                low_mode_masses[-1] - low_mode_masses[-2]) / 2
            edge_r = effective_edge * radii
            relative_tail = np.exp(-edge_r)
            if sector == "scalar":
                relative_tail += 2 * edge_r * expn(3, edge_r)
            tail_estimates += residual_weight * relative_tail
            universal_tails += total_weight(sector) * yukawa_force(radii * first_omitted_lower)
            comparison_totals += yukawa_force(radii[:, None] * comparison[:, 0]) @ comparison[:, 1]
            for index, (mass, weight) in enumerate(modes):
                rows.append((case, sector, index + int(sector == "tensor"),
                             mass, 1 / mass, weight,
                             "shooting" if index < shoots - int(sector == "tensor") else "fem",
                             comparison[index, 0], comparison[index, 1]))
            results[case][sector] = {
                "modes": modes, "comparison": comparison,
                "sum_weight": float(np.sum(force_weights)),
                "total_weight": total_weight(sector), "residual_weight": residual_weight,
                "first_omitted_mass_analytic_lower": first_omitted_lower,
            }
            force_rows[f"{case}_{sector}_excess"] = individual
        force_rows[f"{case}_force_over_Newton"] = totals + tail_estimates
        force_rows[f"{case}_truncated_force"] = totals
        force_rows[f"{case}_estimated_tail_correction"] = tail_estimates
        force_rows[f"{case}_omitted_estimate_upper"] = tails
        force_rows[f"{case}_analytic_tail_using_total_weight"] = universal_tails
        force_rows[f"{case}_difference_from_fem"] = totals - comparison_totals
    return results, rows, force_rows


def audit_momentum(results):
    records = []
    for case in CASE_WALLS:
        for k in (0.003, 0.03, 0.1, 0.3, 1, 10, 100):
            tensor = direct_diagonal("tensor", case, k)
            scalar = direct_diagonal("scalar", case, k)
            normalized = 2 * N * (
                2 * k**2 * tensor / 3 - scalar / (9 * N_WALL[0]**2)
                + H0 / (3 * N_WALL[0])
            )
            truncated = 1.0
            upper_remainder = 0.0
            for sector in ("tensor", "scalar"):
                data = results[case][sector]
                mass, weight = data["modes"].T
                truncated += np.sum(k**2 * weight / (mass**2 + k**2))
                tail_mass = data["first_omitted_mass_analytic_lower"]
                upper_remainder += data["residual_weight"] * k**2 / (tail_mass**2 + k**2)
            records.append((case, k, normalized, truncated, normalized - truncated, upper_remainder))
    return records


def save_csv(path, header, rows):
    with path.open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(header)
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--elements", type=int, default=16384)
    parser.add_argument("--modes", type=int, default=146)
    parser.add_argument("--shoots", type=int, default=14)
    parser.add_argument("--tolerance", type=float, default=1e-13)
    parser.add_argument("--label", default="")
    parser.add_argument("--audit", action="store_true")
    args = parser.parse_args()
    results, rows, force_rows = compute(
        args.elements, args.modes, args.shoots, args.tolerance,
    )
    save_csv(OUTPUT / f"modes{args.label}.csv", (
        "wall_case", "sector", "mode", "mass_times_L", "yukawa_range_over_L", "amplitude",
        "primary_method", "fem_mass_times_L", "fem_amplitude",
    ), rows)
    save_csv(OUTPUT / f"force{args.label}.csv", force_rows, zip(*force_rows.values()))
    if args.audit:
        audit = audit_momentum(results)
        save_csv(OUTPUT / f"momentum_crosscheck{args.label}.csv", (
            "wall_case", "k_times_L", "independent_diagonal_response", "truncated_spectrum",
            "difference", "estimated_tail_upper",
        ), audit)
    for data in results.values():
        for values in data.values():
            del values["modes"]
            del values["comparison"]
    summary = {
        "config": vars(args),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "benchmark": {"X": X, "epsilon": EPSILON, "beta": BETA, "N": N, "n0": N_WALL[0],
                      "n1": N_WALL[1], "D": CASE_WALLS},
        "limit": {"large_radius": 1, "small_radius": 1 + sum(map(total_weight, ("tensor", "scalar")))},
        "sectors": results,
    }
    (OUTPUT / f"force_summary{args.label}.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
