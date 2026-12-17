"""Generate the force figure and representative table from saved force data."""
import csv
import os
from pathlib import Path

for variable in (
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS",
):
    os.environ[variable] = "1"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator
import numpy as np

HERE = Path(__file__).resolve().parent
RADII = (.001, .01, .1, .2, .5, 1, 2, 4, 5, 8, 10, 15, 20, 30, 50, 75, 100, 150)
CASES = {
    "soft": {"color": "#4d4d4d", "label": r"$D_1=1/12$", "style": "--"},
    "stiff": {"color": "#171717", "label": r"$D_1=3$", "style": "-"},
}


def load(filename):
    data = np.genfromtxt(HERE / filename, delimiter=",", names=True)
    return {name: data[name] for name in data.dtype.names}


def main():
    force = load("force.csv")
    bounds = load("force_bounds_refined.csv")
    radii = force["r_over_L"]
    if not np.array_equal(radii, bounds["r_over_L"]):
        raise ArithmeticError("radii differ between the force data and intervals")
    with (HERE / "force_selected.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow([
            "r_over_L", "D1=1/12 numerical", "D1=1/12 certified lower",
            "D1=1/12 certified upper", "D1=3 numerical", "D1=3 certified lower",
            "D1=3 certified upper",
        ])
        for radius in RADII:
            index, = np.nonzero(radii == radius)[0]
            row = [radius]
            for case in CASES:
                row.extend([f"{force[f'{case}_force_over_Newton'][index]:.10f}",
                            f"{bounds[f'{case}_lower'][index]:.10f}",
                            f"{bounds[f'{case}_upper'][index]:.10f}"])
            writer.writerow(row)
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10.5,
        "axes.spines.right": False, "axes.spines.top": False,
        "axes.linewidth": 0.8, "savefig.dpi": 180, "pdf.fonttype": 42,
    })
    fig, ax = plt.subplots(figsize=(8.0, 4.5), layout="constrained")
    ax.set_xscale("log")
    ax.set_xlim(.01, 150)
    ax.set_ylim(.91, 3.12)
    ax.set_xlabel(r"Pair separation $R/L$")
    ax.set_ylabel("Attractive force / long-distance Newtonian force")
    ax.xaxis.set_minor_locator(LogLocator(base=10, subs=(.2, .5)))
    ax.grid(axis="y", linewidth=.6, alpha=.22)
    for case, style in CASES.items():
        color = style["color"]
        ax.fill_between(radii, bounds[f"{case}_lower"], bounds[f"{case}_upper"],
                        color=color, alpha=.19, linewidth=0)
        ax.plot(radii, force[f"{case}_force_over_Newton"], color=color,
                label=style["label"], linestyle=style["style"], linewidth=2)
    ax.axhline(1, color="#505050", linestyle=(0, (1, 3)), linewidth=1)
    ax.axhline(2.985960327612, color="#505050", linestyle=(0, (1, 3)), linewidth=1)
    ax.text(135, 3.01, "Short-distance limit  2.986", color="#505050",
            fontsize=9, ha="right")
    ax.text(.011, 1.04, "Long-distance Newtonian strength", color="#505050", fontsize=9)
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(.01, .44),
              title="Distant-wall stiffness")
    ax.text(.024, .315, "Shading joins bounds at sampled separations", transform=ax.transAxes,
            color="#505050", fontsize=9)
    fig.savefig(HERE / "visible_wall_force.pdf", metadata={"CreationDate": None, "ModDate": None})
    fig.savefig(HERE / "visible_wall_force.png")


if __name__ == "__main__":
    main()
