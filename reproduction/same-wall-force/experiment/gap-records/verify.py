#!/usr/bin/env python3
"""Verify the saved Lee comparisons offline or extract the input records from primary sources."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import reconcile

SOURCE = Path(__file__).resolve().parent
PRIMARY_INPUTS = ("lee_thesis.pdf", "prl_accepted.pdf", "prl_arxiv_v1_source.tar")
OUTPUT_TABLES = (
    "science_runs_a1.csv", "science_centering_a2.csv", "external_calibration_a3.csv",
    "figure_bins.csv", "isolated_bin_links.csv", "bin_membership_diagnostic.csv", "per_run_coverage.csv",
)


def rows(path):
    with path.open(newline="") as table:
        return list(csv.DictReader(table))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def compare_values(actual, expected, location):
    if isinstance(expected, dict) and isinstance(actual, dict):
        require(set(actual) == set(expected), f"{location}: different fields")
        for key, value in expected.items():
            compare_values(actual[key], value, f"{location}/{key}")
    elif isinstance(expected, list) and isinstance(actual, list):
        require(len(actual) == len(expected), f"{location}: different lengths")
        for index, (a, b) in enumerate(zip(actual, expected), 1):
            compare_values(a, b, f"{location}/{index}")
    elif actual != expected:
        try:
            is_close = math.isclose(float(actual), float(expected), rel_tol=1.e-10, abs_tol=1.e-10)
        except (ValueError, TypeError):
            is_close = False
        require(is_close, f"{location}: {actual!r} differs from {expected!r}")


def saved_inputs():
    science, centers, calibration = [rows(SOURCE / name) for name in OUTPUT_TABLES[:3]]
    old = rows(SOURCE.parent / "lee_A1_torques.csv")
    compare_values([{field: row[field] for field in old[0]} for row in science], old, "95-run input")
    stored = rows(SOURCE / "figure_bins.csv")
    figures = {}
    for source, prefix in (("article_source", "arxiv"), ("aps_accepted", "aps_accepted"),
                           ("thesis_figure", "thesis_fig11_1")):
        bins = {}
        for row in stored:
            number = int(row["bin"])
            harmonic = int(row["harmonic"])
            values = tuple(float(row[prefix + suffix]) for suffix in ("_gap_um", "_torque_fNm", "_error_fNm"))
            harmonic_rows = bins.setdefault(number, {})
            require(harmonic not in harmonic_rows, f"Duplicate {source} bin {number} harmonic {harmonic}")
            harmonic_rows[harmonic] = values
        require(sorted(bins) == list(range(1, 42)), f"Expected 41 bins for {source}")
        require(all(set(b) == set(reconcile.HARMONICS) for b in bins.values()), "Missing harmonic")
        figures[source] = [bins[n] for n in sorted(bins)]
    return science, centers, calibration, figures


def primary_inputs(folder):
    versions = {r["filename"]: r for r in json.loads((SOURCE / "sources.json").read_text())}
    for filename in PRIMARY_INPUTS:
        file = folder / filename
        digest = hashlib.sha256(file.read_bytes()).hexdigest()
        require(digest == versions[filename]["sha256"], f"Source hash mismatch for {filename}")
    reconcile.P = folder
    science, centers, calibration = reconcile.read_thesis()
    figures = {name: reconcile.read_figure(name)
               for name in ("article_source", "aps_accepted", "thesis_figure")}
    return science, centers, calibration, figures


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--primary-dir", type=Path,
                        help="Directory containing the three documents listed in README.md")
    args = parser.parse_args()
    inputs = primary_inputs(args.primary_dir.resolve()) if args.primary_dir else saved_inputs()
    with TemporaryDirectory() as directory:
        output = Path(directory)
        reconcile.HERE = output
        reconcile.regenerate(*inputs)
        for name in OUTPUT_TABLES:
            compare_values(rows(output / name), rows(SOURCE / name), name)
        summary = json.loads((output / "checks.json").read_text())
        compare_values(summary, json.loads((SOURCE / "checks.json").read_text()), "checks.json")
    print("Source: " + ("hash-verified primary documents" if args.primary_dir else "supplied numeric tables"))
    print("Reconciled 95 runs and 41 bins in each of three figures; 122 fitted figure rows and 123 measurements per figure.")
    shifts = summary["isolated"]
    print(f"16 isolated matches, median plotted minus tabulated gap: arXiv "
          f"{shifts['arxiv_minus_table_gap_um']['median']:+.3f} µm, thesis "
          f"{shifts['thesis_figure_minus_table_gap_um']['median']:+.3f} µm.")
    print(f"{summary['partition']['bins_same_without_absolute_display_gap']}/41 memberships repeat with absolute plotted gap omitted.")
    print(f"{len(summary['table']['science_ids_in_a2'])} science IDs in A.2; "
          f"{len(summary['table']['science_ids_in_a3'])} in A.3. All generated comparisons agree.")


if __name__ == "__main__":
    main()
