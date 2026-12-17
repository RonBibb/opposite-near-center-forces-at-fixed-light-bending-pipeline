"""Enclose the sparse light spectrum and associated point-force band with Arb."""
import argparse
import csv
import json
from pathlib import Path

from flint import __version__ as flint_version, arb, arb_series, ctx

# Defaults can be refined before running the certificate.
ctx.prec = 144
ctx.cap = 22
ctx.threads = 1
X = arb("1.4107196860610394")
EPSILON = arb("0.01")
BETA = arb(100)
DECAY = (-2 * X).exp()
H0 = EPSILON * (2 * X - 1 + DECAY) / 12
H1 = EPSILON * ((2 * X + 1) * DECAY - 1) / 12
N0, N1 = 1 - 2 * BETA * H0, 1 + 2 * BETA * H1
DISK = arb(1) / 8
# Uniform bounds on |a| and |a^(-1)| over all local complex disks.
LOG_A_ABS = EPSILON * (1 + (2 * X * DISK).exp() + (1 + DISK) * (1 - DECAY)) / 12
SCALES = {"tensor": arb(1), "scalar": arb(400)}
OUTPUT = Path(__file__).resolve().parent
TARGETS = [
    ("common", "tensor", 1, "0.1413498823768051"),
    ("soft", "scalar", 0, "0.0814237587553722"),
    ("soft", "scalar", 1, "2.189787959191792"),
    ("stiff", "scalar", 0, "0.4038315819982635"),
    ("stiff", "scalar", 1, "2.3048404405762635"),
]


def enclosure(value):
    """Outward endpoint decimal strings plus the exact Arb midpoint/radius."""
    scale = 10**15
    low = (value.lower() * scale).floor()
    high = (value.upper() * scale).ceil()
    return {"rounded_outward_scaled_by_1e15": [str(int(low.unique_fmpz())),
                                               str(int(high.unique_fmpz()))],
            "arb": value.repr()}


def coefficients(y, sector, lam):
    position = arb_series([y, 1])
    decay = (-2 * X * position).exp()
    log_a = EPSILON * (1 - decay - position * (1 - DECAY)) / 12
    scale = SCALES[sector]
    if sector == "tensor":
        f = scale * (-4 * log_a).exp()
        minus_w_over_scale = -(2 * log_a).exp() / scale
        return f, lam * minus_w_over_scale, minus_w_over_scale
    f = scale * EPSILON * X**2 * (2 * log_a - 2 * X * position).exp()
    w = (-4 * log_a + 2 * X * position).exp() / (EPSILON * X**2)
    minus_w_over_scale = -w / scale
    g = 2 * (-2 * log_a).exp() / (3 * scale) + lam * minus_w_over_scale
    return f, g, minus_w_over_scale


def matrix_norm_bound(sector, lam, derivative):
    scale = SCALES[sector]
    multiplier = lam.abs_upper() + int(derivative)
    if sector == "tensor":
        f_bound = scale * (4 * LOG_A_ABS).exp()
        w_bound = (2 * LOG_A_ABS).exp()
        return f_bound.max(multiplier * w_bound / scale)
    f_bound = scale * EPSILON * X**2 * (2 * LOG_A_ABS + 2 * X * DISK).exp()
    q_bound = 2 * (2 * LOG_A_ABS).exp() / 3
    w_bound = (4 * LOG_A_ABS + 2 * X * (1 + DISK)).exp() / (EPSILON * X**2)
    return f_bound.max((q_bound + multiplier * w_bound) / scale)


def convolution(coefficients, values, order):
    return sum(coefficients[index] * values[order - index] for index in range(order + 1))


def horner(coefficients, coordinate):
    result = arb(0)
    for coefficient in reversed(coefficients):
        result = result * coordinate + coefficient
    return result


def solve(sector, lam, initial, cells, degree, derivative=False):
    """ODE with j divided by SCALES[sector], optionally differentiated in lam."""
    step = arb(1) / cells
    ratio = step / DISK
    matrix_bound = matrix_norm_bound(sector, lam, derivative)
    tail_factor = (matrix_bound * DISK).exp() * ratio**(degree + 1) / (1 - ratio)
    state = list(initial)
    for cell in range(cells):
        f, g, g_derivative = coefficients(cell * step, sector, lam)
        u, j = [state[0]], [state[1]]
        if derivative:
            u_derivative, j_derivative = [state[2]], [state[3]]
        for order in range(degree):
            u.append(convolution(f, j, order) / (order + 1))
            j.append(convolution(g, u, order) / (order + 1))
            if derivative:
                u_derivative.append(convolution(f, j_derivative, order) / (order + 1))
                next_derivative = (
                    convolution(g, u_derivative, order) + convolution(g_derivative, u, order)
                )
                j_derivative.append(next_derivative / (order + 1))
        polys = (u, j, u_derivative, j_derivative) if derivative else (u, j)
        largest = max(float(value.abs_upper()) for value in state)
        # The integer power-of-two bound is checked in Arb, so the floating
        # estimate only selects a candidate and cannot weaken the enclosure.
        bound = arb(1)
        while float(bound) < largest or any(not bound >= x.abs_upper() for x in state):
            bound *= 2
        error = arb(0, (tail_factor * bound).upper())
        state = [horner(poly, step) + error for poly in polys]
    return state


def wall(sector, case):
    if sector == "tensor":
        return (arb(0), arb(0)), (BETA, BETA)
    right_stiffness = arb(1) / 12 if case == "soft" else arb(3)
    return (2 * BETA / (3 * N0), 2 * BETA / (3 * N1)), (
        2 / (3 * EPSILON * X**2), 2 / (right_stiffness * EPSILON * X**2 * DECAY),
    )


def inertia_count(sector, case, lam, cells, degree):
    # For lam below the lower Dirichlet eigenvalue, the bulk trace-zero
    # Schur block is positive. Its complement is only two by two.
    if not lam < arb.pi()**2 - arb("0.01"):
        raise ArithmeticError("parameter outside the guaranteed Dirichlet interval")
    m00, _ = solve(sector, lam, [arb(1), arb(0)], cells, degree)
    m01, m11 = solve(sector, lam, [arb(0), arb(1)], cells, degree)
    if not m01 > 0:
        raise ArithmeticError("unresolved Dirichlet transfer sign")
    scale = SCALES[sector]
    spring, inertia = wall(sector, case)
    off = -scale / m01
    k00 = -off * m00 + spring[0] - lam * inertia[0]
    k11 = -off * m11 + spring[1] - lam * inertia[1]
    determinant = k00 * k11 - off**2
    trace = k00 + k11
    if determinant < 0:
        return 1
    if determinant > 0 and trace > 0:
        return 0
    if determinant > 0 and trace < 0:
        return 2
    raise ArithmeticError(f"Unresolved inertia at {sector}, {case}, {lam}: {determinant}")


def weight_enclosure(sector, case, lam, cells, degree, volume):
    spring, inertia = wall(sector, case)
    scale = SCALES[sector]
    initial = [arb(1), (spring[0] - lam * inertia[0]) / scale, arb(0), -inertia[0] / scale]
    u, _, u_lam, j_lam = solve(sector, lam, initial, cells, degree, derivative=True)
    residual_derivative = scale * j_lam + (spring[1] - lam * inertia[1]) * u_lam - inertia[1] * u
    norm_squared = -u * residual_derivative
    if not norm_squared > 0:
        raise ArithmeticError("unresolved positive kinetic norm")
    if sector == "tensor":
        return 4 * volume / (3 * norm_squared)
    return 2 * volume / (9 * N0**2 * lam * norm_squared)


def bulk_volume(cells, degree):
    step = arb(1) / cells
    ratio = step / DISK
    tail = (2 * LOG_A_ABS).exp() * ratio**(degree + 1) / (1 - ratio)
    volume = 2 * BETA
    for cell in range(cells):
        position = arb_series([cell * step, 1])
        decay = (-2 * X * position).exp()
        exponent = EPSILON * (1 - decay - position * (1 - DECAY)) / 6
        coefficients = exponent.exp()
        volume += sum(coefficients[i] * step**(i + 1) / (i + 1) for i in range(degree + 1))
        volume += arb(0, (step * tail).upper())
    return volume


def force_factor(x):
    return (1 + x) * (-x).exp()


def pointwise_range(mass, weight, r):
    return (weight.lower() * force_factor(mass.upper() * r)).lower(), (
        weight.upper() * force_factor(mass.lower() * r)).upper()


def total_weight(volume):
    return (
        4 * volume / 3 * (1 / BETA - 1 / volume),
        2 * volume / (9 * N0**2) * (3 * N0**2 / (2 * volume) + 3 * H0 * N0),
    )


def conservative_force_bounds(case, cases, volume, r):
    all_weights = total_weight(volume)
    upper, lower = arb(1), arb(1)
    for weights_sum, modes in zip(all_weights, (cases["common"], cases[case])):
        residual_upper = weights_sum.upper()
        for mass, weight in modes:
            partial_lower, partial_upper = pointwise_range(mass, weight, r)
            lower += partial_lower
            upper += partial_upper
            residual_upper -= weight.lower()
        first_omitted_lower = (arb.pi()**2 - arb("0.01")).sqrt().lower()
        upper += residual_upper * force_factor(first_omitted_lower * r)
    if not r > 0:
        raise ArithmeticError("radial bounds require a positive radius")
    # Also apply the analytic UV lower bound from the exponential tensor trial
    # and scalar left-endpoint inertia. At every radius force <= full UV sum.
    short_limit = 1 + sum(all_weights)
    tensor_energy_ratio = (
        ((EPSILON / 3).exp() + (EPSILON / 6).exp()) * r / 2 + BETA * (-2 / r).exp()
    )
    scalar_inertia = wall("scalar", case)[1][0]
    fourier_loss_bound = (
        4 * volume * tensor_energy_ratio / (3 * BETA**2)
        + 2 * volume * r**2 / (9 * N0**2 * scalar_inertia)
    )
    lower = lower.max(short_limit - arb(3) / 2 * fourier_loss_bound).lower()
    upper = upper.min(short_limit).upper()
    return lower, upper


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells", type=int, default=128)
    parser.add_argument("--degree", type=int, default=17)
    parser.add_argument("--lambda-radius", default="1e-10")
    parser.add_argument("--label", default="")
    args = parser.parse_args()
    if not 8 < args.cells or not 1 <= args.degree < ctx.cap:
        raise ValueError("need >8 cells and a positive Taylor degree below the cap")
    modes = {"common": [], "soft": [], "stiff": []}
    records = []
    volume = bulk_volume(args.cells, args.degree)
    for case, sector, order, decimal_mass in TARGETS:
        center = arb(decimal_mass)**2
        radius = arb(args.lambda_radius)
        low, high = center - radius, center + radius
        counts = [inertia_count(sector, case, lam, args.cells, args.degree) for lam in (low, high)]
        if counts != [order, order + 1]:
            raise ArithmeticError(f"unexpected mode counts {counts} for {case}, {sector}, {order}")
        lam = low.union(high)
        mass = lam.sqrt()
        weight = weight_enclosure(sector, case, lam, args.cells, args.degree, volume)
        records.append({"case": case, "sector": sector, "mode": order, "inertia_counts": counts,
                        "mass_times_L": enclosure(mass), "amplitude": enclosure(weight)})
        modes[case].append((mass, weight))
    with (OUTPUT / f"certified_light{args.label}.json").open("w") as file:
        json.dump({"configuration": vars(args), "python_flint": flint_version,
                   "N": enclosure(volume), "modes": records}, file, indent=2)
        file.write("\n")
    with (OUTPUT / "force.csv").open() as file:
        r_values = [r["r_over_L"] for r in csv.DictReader(file)]
    with (OUTPUT / f"force_bounds{args.label}.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(("r_over_L", "soft_lower", "soft_upper", "stiff_lower", "stiff_upper"))
        for decimal_radius in r_values:
            line = [decimal_radius]
            for case in ("soft", "stiff"):
                low, high = conservative_force_bounds(case, modes, volume, arb(decimal_radius))
                # Round out at 10 decimal places, without float conversion.
                for edge in ((10**10 * low).floor(), (10**10 * high).ceil()):
                    major, minor = divmod(int(edge.unique_fmpz()), 10**10)
                    line.append(f"{major}.{minor:010d}")
            writer.writerow(line)


if __name__ == "__main__":
    main()
