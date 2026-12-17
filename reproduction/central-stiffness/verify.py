"""Verify the enclosed central-force moments against the bounds used in the article."""
import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RECEIPT = ROOT / "data" / "certified_linux.json"
PI_LO = Q("3.141592653589793238462643383279")
PI_HI = Q("3.141592653589793238462643383280")
# Bounds in Section 5, expressed in units of 10^-8.
CLAIMS = {"2.405": ("-2.979", "-0.2227"), "2.44": ("0.2833", "3.063")}
METADATA = {"elapsed_seconds", "platform", "python", "hostname", "cpu_affinity",
            "workers", "implementation_SHA256", "input_SHA256"}


def interval(pair):
    lo, hi = Q(pair["lower"]), Q(pair["upper"])
    if lo > hi:
        raise ValueError("Reversed interval")
    return lo, hi


def verify(receipt):
    if receipt["status"] != "PASS" or not receipt["controls"] or not all(receipt["controls"].values()):
        raise ValueError("Failed or missing reference controls")
    s_lo, s_hi = interval(receipt["s"])
    t_lo, t_hi = interval(receipt["tensor_force_moment"])
    if min(s_lo, t_lo) <= 0:
        raise ValueError("Expected positive normalizations")
    points = {Q(row["D"]): row for row in receipt["points"]}
    for d, (lower, upper) in CLAIMS.items():
        row = points[Q(d)]
        i_lo, i_hi = interval(row["scalar_force_moment"])
        # C = (I_S/s - 6 I_T)/(54 pi^2). Evaluate outward using exact rationals.
        numerator = [i_lo / s_hi - 6*t_hi, i_hi / s_lo - 6*t_lo]
        corners = [10**8 * a / (54*b*b) for a in numerator for b in (PI_LO, PI_HI)]
        saved = interval(row["outward_acceleration_per_energy_per_radius"])
        extrema = [min(corners), max(corners), *(10**8*x for x in saved)]
        if min(extrema) < Q(lower) or max(extrema) > Q(upper):
            raise ValueError(f"Central coefficient at D={d} exceeds the printed bounds")
        print(f"D={d}: {lower} <= 10^8 C <= {upper}")
    if not Q("2.440") < Q(receipt["bare_convexity_threshold"]) == Q("2.8214393721220788"):
        raise ValueError("Positive comparison stiffness must lie below 2X")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", type=Path, help="compare all scientific fields of a regenerated receipt")
    args = parser.parse_args()
    reference = json.loads(RECEIPT.read_text())
    verify(reference)
    if args.replay:
        replay = json.loads(args.replay.read_text())
        for key in (reference.keys() | replay.keys()) - METADATA:
            if key not in reference or key not in replay or reference[key] != replay[key]:
                raise ValueError(f"Regenerated scientific field differs: {key}")
        print("All scientific fields match the archived certificate.")


if __name__ == "__main__":
    main()
