"""Check the visible-wall asymptotic coefficients in the original benchmark."""
from flint import arb, ctx

ctx.prec = 120
X = arb("1.4107196860610394")
epsilon = arb("0.01")
beta = arb(100)
# sigma_0 = -1, both endpoint warp factors equal one, d_0 = beta.
H0 = epsilon * (2 * X - 1 + (-2 * X).exp()) / 12
n0 = 1 - 2 * beta * H0
assert n0 > 0
x = (n0 - 1) / (2 * n0)

# N = 2 beta + integral_0^1 a(y)^2 dy. The paper gives 0 <= log(a) < epsilon/12.
N = 2 * beta + arb(1).union((epsilon / 6).exp())
tensor_ratio = N / beta
phi_ratio = 2 * N * (2 - x) / (3 * beta)
psi_ratio = 2 * N * (1 + x) / (3 * beta)
slip = (1 + x) / (2 - x)

checks = [
    ("tensor UV/IR", tensor_ratio, "2.00999", "2.01002"),
    ("time potential UV/IR", phi_ratio, "2.98595", "2.98599"),
    ("spatial potential UV/IR", psi_ratio, "1.03404", "1.03406"),
    ("UV spatial/time potential", slip, "0.34630272", "0.34630275"),
]
for name, value, lower, upper in checks:
    if not (arb(lower) < value and value < arb(upper)):
        raise ArithmeticError(f"{name}: enclosure outside stated bounds: {value}")
    print(f"{lower} < {name} < {upper}")

# Two dimensionless momenta q = k_phys L in the tensor channel.
# The warped form lies between the flat form and exp(epsilon/3) times it.
for q, lower, upper in [
    (arb("0.1"), "1.330", "1.335"),
    (arb("0.3"), "1.815", "1.822"),
]:
    load = beta * q**2
    m11 = q.cosh()
    m12 = q.sinh() / q
    m21 = q * q.sinh()
    flat = (m11 + load * m12) / (m21 + 2 * load * m11 + load**2 * m12)
    scaled_flat = N * q**2 * flat
    warped = ((-epsilon / 3).exp() * scaled_flat).union(scaled_flat)
    if not (arb(lower) < warped and warped < arb(upper)):
        raise ArithmeticError(f"diagonal tensor enclosure at {q}: {warped}")
    print(f"{lower} < normalized diagonal tensor response at q={float(q):.1f} < {upper}")
