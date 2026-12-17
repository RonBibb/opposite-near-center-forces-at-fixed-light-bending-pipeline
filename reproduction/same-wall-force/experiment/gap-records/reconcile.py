#!/usr/bin/env python3
"""Extract Lee's public records and reconcile display coordinates without a force fit."""
import csv
import json
import math
import re
import statistics as stats
import subprocess
from decimal import Decimal
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
P = HERE / "primary"
BASE = HERE.parent
HARMONICS = (120, 18, 54)
NUMBER = r"-?(?:\d+(?:\.\d*)?|\.\d+)"
RUN = r"(?:run|kun)\d{4}[a-z]?"
PAIR = rf"({NUMBER})\s*±\s*({NUMBER})"
XY = re.compile(rf"M ({NUMBER}) ({NUMBER}) L ({NUMBER}) ({NUMBER})\s*")


def save_csv(name, rows):
    with (HERE / name).open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def pdf_text(name):
    output = subprocess.check_output(["pdftotext", "-layout", P / name, "-"])
    return output.decode().split("\f")


def read_thesis():
    pages = pdf_text("lee_thesis.pdf")
    science, centers, calibration = [], [], []
    science_pattern = re.compile(rf"^\s*({RUN})\s+" + r"\s+".join([PAIR] * 4) + r"\s*$")
    center_pattern = re.compile(rf"^\s*([0-4])\s+({RUN})\s+({NUMBER})\s+({NUMBER})\s+{PAIR}\s*$")
    lateral = re.compile(rf"^\s*({RUN})\s+({NUMBER})\s+({NUMBER})\s+{PAIR}\s+{PAIR}\s*$")
    vertical = re.compile(rf"^\s*({RUN})\s+({NUMBER})\s+{PAIR}\s*$")
    fixed = re.compile(rf"^\s*({RUN})\s+{PAIR}\s+{PAIR}\s*$")
    for printed_page in range(146, 155):
        block = pages[printed_page + 11]
        assert block.splitlines()[0].strip() == str(printed_page)
        for line in block.splitlines():
            if printed_page <= 150 and (match := science_pattern.fullmatch(line)):
                names = ("run", "gap_um", "sd_gap_um", "t120", "sd120", "t18", "sd18", "t54", "sd54")
                science.append(dict(zip(names, match.groups())) | {"thesis_page": printed_page})
            if 150 <= printed_page <= 152 and (match := center_pattern.fullmatch(line)):
                names = ("center_set", "run", "xmic_mm", "ymic_mm", "N120_fNm", "sd_N120_fNm")
                centers.append(dict(zip(names, match.groups())) | {"section": "A.2", "thesis_page": printed_page})
            if printed_page >= 152:
                record = {"run": "", "kind": "", "xmic_mm": "", "ymic_mm": "", "zmic_mm": "",
                          "Ncos_fNm": "", "sd_Ncos_fNm": "", "Nsin_fNm": "", "sd_Nsin_fNm": "",
                          "N_magnitude_fNm": "", "sd_N_magnitude_fNm": "", "section": "A.3",
                          "thesis_page": printed_page}
                if match := lateral.fullmatch(line):
                    names = ("run", "xmic_mm", "ymic_mm", "Ncos_fNm", "sd_Ncos_fNm", "Nsin_fNm", "sd_Nsin_fNm")
                    record.update(zip(names, match.groups()))
                    record["kind"] = "external_4w_lateral_scan"
                elif match := vertical.fullmatch(line):
                    names = ("run", "zmic_mm", "N_magnitude_fNm", "sd_N_magnitude_fNm")
                    record.update(zip(names, match.groups()))
                    record["kind"] = "external_3w_vertical_scan"
                elif match := fixed.fullmatch(line):
                    names = ("run", "Ncos_fNm", "sd_Ncos_fNm", "Nsin_fNm", "sd_Nsin_fNm")
                    record.update(zip(names, match.groups()))
                    record.update(kind="external_3w_fixed", xmic_mm="-314.67", ymic_mm="-310.99", zmic_mm="-294.96")
                if record["run"]:
                    calibration.append(record)
    assert len(science) == len({row["run"] for row in science}) == 95
    prior = list(csv.DictReader((BASE / "lee_A1_torques.csv").open()))
    assert len(prior) == len(science)
    for a, b in zip(prior, science):
        assert a["run"] == b["run"]
        assert all(Decimal(a[key]) == Decimal(b[key]) for key in a if key != "run")
    assert len(centers) == 46
    assert [sum(row["kind"] == kind for row in calibration) for kind in
            ("external_4w_lateral_scan", "external_3w_vertical_scan", "external_3w_fixed")] == [12, 11, 10]
    return science, centers, calibration


def get_vector(source):
    if source == "article_source":
        filename = "prl_arxiv_fig5a.pdf"
        panel = subprocess.check_output(["tar", "-xOf", P / "prl_arxiv_v1_source.tar", "fig5a.pdf"])
        args = []
    elif source == "aps_accepted":
        filename = "prl_accepted.pdf"
        args = ["-f", "5", "-l", "5"]
    else:
        filename = "lee_thesis.pdf"
        args = ["-f", "136", "-l", "136"]
    if source == "article_source":
        svg = subprocess.check_output(["pdftocairo", "-svg", "-", "-"], input=panel)
    else:
        svg = subprocess.check_output(["pdftocairo", "-svg", *args, P / filename, "-"])
    return ET.fromstring(svg)


def read_figure(source):
    # Axis anchors are the two labelled major x ticks (100 and 1000 µm) and the
    # y ticks at 0 and 2 fN m. The x coordinate of each legend handle is excluded.
    geometry = {
        "thesis_figure": ("71.731, 470.2", (1282.372672, 3108.828117),
                          (571.644654, 2750.530125), 3603.206456),
        "aps_accepted": ("322.691, 411.463", (1376.826307, 3333.264300),
                         (629.817554, 2907.461785), 3626.964990),
        "article_source": ("0, 330", (1376.796875, 3333.242188),
                           (629.843750, 2907.460938), 3626.992188),
    }
    transform, anchors_x, anchors_y, legend_x = geometry[source]
    colors = ("rgb(12.205505%, 46.702576%, 70.506287%)", "rgb(100%, 49.804688%, 5.499268%)",
              "rgb(17.30957%, 62.693787%, 17.30957%)") if source == "thesis_figure" else (
                  "rgb(0%, 0%, 100%)", "rgb(0%, 50%, 0%)", "rgb(100%, 0%, 0%)")
    mapping = dict(zip(colors, HARMONICS))
    points = {h: {} for h in HARMONICS}
    tick_x, tick_y = set(), set()
    for element in get_vector(source).iter():
        if transform + ")" not in element.get("transform", ""):
            continue
        match = XY.fullmatch(element.get("d", ""))
        if not match:
            continue
        x0, y0, x1, y1 = (float(value) for value in match.groups())
        stroke = element.get("stroke")
        if stroke == "rgb(0%, 0%, 0%)":
            if x0 == x1:
                tick_x.add(x0)
            if y0 == y1:
                tick_y.add(y0)
        if stroke in mapping and x0 == x1 and x0 != legend_x:
            assert x0 not in points[mapping[stroke]]
            gy = anchors_y[1] - anchors_y[0]
            gx = anchors_x[1] - anchors_x[0]
            points[mapping[stroke]][x0] = (100 * 10**((x0 - anchors_x[0]) / gx),
                                           (y0 + y1 - 2 * anchors_y[0]) / gy,
                                           abs(y0 - y1) / gy)
    assert set(anchors_x) <= tick_x and set(anchors_y) <= tick_y
    xs = sorted(points[18])
    assert len(xs) == 41 and all(xs == sorted(points[h]) for h in HARMONICS)
    return [{h: points[h][x] for h in HARMONICS} for x in xs]


def describe(values):
    return {"count": len(values), "min": min(values), "median": stats.median(values), "max": max(values),
            "max_abs": max(map(abs, values)), "rms": math.sqrt(stats.mean(value**2 for value in values))}


def weighted_torque(rows, harmonic):
    errors = [float(row[f"sd{harmonic}"]) for row in rows]
    weights = [error**-2 for error in errors]
    return (
        sum(w * float(row[f"t{harmonic}"]) for w, row in zip(weights, rows)) / sum(weights),
        sum(weights)**-.5)


def gap(row):
    return float(row["gap_um"])


def reconcile_figures(science, figs):
    prior = list(csv.DictReader((BASE / "lee_fig5_bins.csv").open()))
    arxiv_by_gap = {(h, triplet[0]): triplet for b in figs["article_source"] for h, triplet in b.items()}
    for row in prior:
        triplet = arxiv_by_gap[int(row["harmonic"]), float(row["gap_um"])]
        assert abs(triplet[1] - float(row["torque_fNm"])) < 1e-12
        assert abs(triplet[2] - float(row["error_fNm"])) < 1e-12
    assert len(prior) == 122
    figures = []
    isolated = []
    for index, (arxiv, aps, thesis) in enumerate(zip(*figs.values()), 1):
        article_gap = arxiv[18][0]
        nearby = [row for row in science if abs(gap(row) - article_gap) < 10]
        for h in HARMONICS:
            a, b, c = arxiv[h], aps[h], thesis[h]
            figures.append(dict(bin=index, harmonic=h, arxiv_gap_um=a[0], arxiv_torque_fNm=a[1], arxiv_error_fNm=a[2],
                                aps_accepted_gap_um=b[0], aps_accepted_torque_fNm=b[1], aps_accepted_error_fNm=b[2],
                                thesis_fig11_1_gap_um=c[0], thesis_fig11_1_torque_fNm=c[1], thesis_fig11_1_error_fNm=c[2]))
            if len(nearby) == 1 and article_gap > 150:
                row = nearby[0]
                isolated.append(dict(bin=index, harmonic=h, run=row["run"], table_gap_um=gap(row),
                                     arxiv_minus_table_gap_um=a[0] - gap(row),
                                     thesis_figure_minus_table_gap_um=c[0] - gap(row),
                                     arxiv_to_table_amplitude_ratio=a[1] / float(row[f"t{h}"]),
                                     thesis_figure_to_table_amplitude_ratio=c[1] / float(row[f"t{h}"]),
                                     arxiv_error_to_table_ratio=a[2] / float(row[f"sd{h}"]),
                                     thesis_figure_error_to_table_ratio=c[2] / float(row[f"sd{h}"])))
    assert sum(row["harmonic"] == 18 for row in isolated) == 16
    return figures, isolated


def display_score(group, bin_rows, shift, scale):
    mean_gap = stats.mean(map(gap, group))
    delta_gap = (mean_gap + shift) - bin_rows[0]["arxiv_gap_um"]
    error_ratios = []
    torque_differences = []
    for row, h in zip(bin_rows, HARMONICS):
        torque, error = weighted_torque(group, h)
        error_ratios.append(row["arxiv_error_fNm"] / (scale * error) - 1)
        torque_differences.append((row["arxiv_torque_fNm"] - scale * torque) / (scale * error))
    return delta_gap, error_ratios, torque_differences


def reconstruct_membership(science, figure_rows, isolated):
    """Find a contiguous partition of sorted runs; scores are matching heuristics."""
    isolated_18 = [row for row in isolated if row["harmonic"] == 18]
    shift = stats.median(row["arxiv_minus_table_gap_um"] for row in isolated_18)
    scale = stats.median(row["arxiv_to_table_amplitude_ratio"] for row in isolated_18)
    bins = [figure_rows[start:start + 3] for start in range(0, len(figure_rows), 3)]

    def partition(reverse_ties, shift_for_score, gap_scale, error_scale, torque_weight, scale_for_score=scale):
        ordered = sorted(science, key=lambda row: row["run"], reverse=reverse_ties)
        ordered.sort(key=gap)
        states = {0: (0, [])}
        for bin_rows in bins:
            next_states = {}
            for start, (total, path) in states.items():
                for stop in range(start + 1, len(ordered) + 1):
                    group = ordered[start:stop]
                    if gap(group[-1]) - gap(group[0]) > 2.01:
                        break
                    delta, errors, torques = display_score(group, bin_rows, shift_for_score, scale_for_score)
                    score = total + (delta / gap_scale)**2 + sum((value / error_scale)**2 for value in errors)
                    score += torque_weight * sum(value**2 for value in torques)
                    if stop not in next_states or score < next_states[stop][0]:
                        next_states[stop] = (score, path + [group])
            states = next_states
        return states[len(ordered)][1]

    main = partition(False, shift, .20, .03, .25)
    variants = [
        partition(True, shift, .20, .03, .25),
        partition(False, shift, .20, .03, 0),
        partition(False, shift - .10, .40, .06, .25),
        partition(False, shift + .10, .12, .015, .25),
    ]
    no_x = partition(False, 0, math.inf, .03, .25)
    no_x_or_scale = partition(False, 0, math.inf, .03, .25, 1.0)
    bin_links = []
    run_links = {}
    for index, (group, bin_rows) in enumerate(zip(main, bins), 1):
        member_set = {row["run"] for row in group}
        stable = all(member_set == {row["run"] for row in variant[index - 1]} for variant in variants)
        independent = {row["run"] for row in no_x[index - 1]}
        independent_unscaled = {row["run"] for row in no_x_or_scale[index - 1]}
        delta, errors, torques = display_score(group, bin_rows, shift, scale)
        mean_gap = stats.mean(map(gap, group))
        record = dict(bin=index, runs_ordered_by_A1_gap="|".join(row["run"] for row in group),
                      count=len(group), membership_stable_in_four_alternate_scores=stable,
                      matching_without_absolute_display_gap=member_set == independent,
                      matching_without_absolute_display_gap_or_torque_scale=member_set == independent_unscaled,
                      without_absolute_display_gap_run_ids="|".join(sorted(independent)),
                      without_absolute_display_gap_or_torque_scale_run_ids="|".join(sorted(independent_unscaled)),
                      arxiv_minus_mean_A1_gap_um_without_absolute_display_gap=bin_rows[0]["arxiv_gap_um"] -
                          stats.mean(map(gap, no_x[index - 1])),
                      mean_tabulated_gap_um=mean_gap, max_minus_min_tabulated_gap_um=gap(group[-1]) - gap(group[0]),
                      arxiv_display_gap_um=bin_rows[0]["arxiv_gap_um"],
                      aps_accepted_display_gap_um=bin_rows[0]["aps_accepted_gap_um"],
                      thesis_figure_display_gap_um=bin_rows[0]["thesis_fig11_1_gap_um"],
                      arxiv_minus_mean_A1_gap_um=-delta + shift,
                      thesis_figure_minus_mean_A1_gap_um=bin_rows[0]["thesis_fig11_1_gap_um"] - mean_gap)
        for h, error, torque in zip(HARMONICS, errors, torques):
            record[f"error_ratio_minus_one_{h}"] = error
            record[f"torque_difference_in_display_error_units_{h}"] = torque
        for row in group:
            run_links[row["run"]] = record
        bin_links.append(record)
    assert len(run_links) == 95
    return bin_links, run_links


def run_coverage(science, centers, calibration, run_links):
    # Appendix A.2 overlap is joined only on an identical printed run ID.
    a2 = {row["run"]: row for row in centers}
    a3 = {row["run"]: row for row in calibration}
    notes = {
        "run6659": ("Fig. 7.4, p. 76", 81, "", 12420, "",
                    "rounded reported face-to-face gap and measured turntable period"),
        "run6929": ("Fig. 7.7, p. 82", "", 28, "", 1.4,
                    "approximate shared pendulum-screen description and 18th-harmonic frequency"),
        "kun6840": ("Fig. 7.7, p. 82 (run6840)", "", 28, "", 4.2,
                    "same base acquisition ID; A.1 specifies missing-read interpolation for kun labels"),
        "run6962": ("Table 10.1, p. 114", "", "", "", "",
                    "one of three zero-bias records grouped at similar setup; no individual zp value"),
    }
    rows = []
    for row in science:
        run = row["run"]
        link = run_links[run]
        center = a2.get(run, {})
        source, total, sp, period, frequency, remark = notes.get(run, ("", "", "", "", "", ""))
        # A.2 says after run6792. These are text-derived epoch tags, with no as-run x,y imputation.
        epoch = "post_run6792_center_reference_sets_3_4" if int(run[3:7]) > 6792 else "earlier_center_reference"
        rows.append(dict(
            run=run, appendix_a1_page=row["thesis_page"], tabulated_total_gap_um=row["gap_um"],
            tabulated_gap_error_um=row["sd_gap_um"], reduced_three_harmonics_available=True,
            processed_missing_read=run.startswith("kun"), inferred_display_bin=link["bin"],
            inferred_display_bin_run_count=link["count"], inferred_arxiv_display_bin_gap_um=link["arxiv_display_gap_um"],
            inferred_bin_membership_agrees_without_absolute_display_gap=link["matching_without_absolute_display_gap"],
            fitted_science_run_gap_um="", collaboration_final_science_run_gap_um="",
            appendix_a2_page=center.get("thesis_page", ""), appendix_a2_set=center.get("center_set", ""),
            appendix_a2_raw_xmic_mm=center.get("xmic_mm", ""), appendix_a2_raw_ymic_mm=center.get("ymic_mm", ""),
            centering_epoch_from_app_a2_text=epoch, final_radial_model_offset_um="",
            same_id_in_external_a3=run in a3, named_partial_source=source,
            named_rounded_total_gap_um=total, named_approx_pendulum_screen_gap_um=sp,
            named_turntable_period_s=period, named_harmonic18_frequency_mHz=frequency, named_partial_notes=remark,
            science_run_sweep_id="", science_run_harmonic_calibration="", raw_cos_sin_records="",
            science_run_stage_z_or_capacitance="", science_run_tilt_or_correction_values="",
            complete_as_run_metrology=False,
        ))
    return rows


def summarize(science, centers, calibration, coverage, figures, isolated, bin_links):
    summary = {
        "table": {
            "science_runs": len(science), "gap_um": describe([gap(row) for row in science]),
            "table_gaps_below_headline_52um": [row["run"] for row in science if gap(row) < 52],
            "table_gaps_below_52um_after_diagnostic_shift": [
                row["run"] for row in science if gap(row) + stats.median(
                    r["arxiv_minus_table_gap_um"] for r in isolated if r["harmonic"] == 18) < 52],
            "a2_centering_rows": len(centers), "a3_external_calibration_rows": len(calibration),
            "science_ids_in_a2": [row["run"] for row in coverage if row["appendix_a2_set"] != ""],
            "science_ids_in_a3": [row["run"] for row in coverage if row["same_id_in_external_a3"]],
            "complete_as_run_metrology": sum(row["complete_as_run_metrology"] for row in coverage),
        },
        "figure": {
            "bins": len(bin_links),
            "arxiv_display_gap_um": describe([row["arxiv_display_gap_um"] for row in bin_links]),
            "aps_minus_arxiv_gap_um": describe([row["aps_accepted_display_gap_um"] -
                                               row["arxiv_display_gap_um"] for row in bin_links]),
            "thesis_plot_minus_arxiv_gap_um": describe([row["thesis_figure_display_gap_um"] -
                                                       row["arxiv_display_gap_um"] for row in bin_links]),
            "max_abs_aps_minus_arxiv_torque_fNm": max(abs(row["aps_accepted_torque_fNm"] -
                                                         row["arxiv_torque_fNm"]) for row in figures),
            "max_abs_aps_minus_arxiv_error_fNm": max(abs(row["aps_accepted_error_fNm"] -
                                                        row["arxiv_error_fNm"]) for row in figures),
        },
        "isolated": {
            key: describe([row[key] for row in isolated if row["harmonic"] == 18])
            for key in ("arxiv_minus_table_gap_um", "thesis_figure_minus_table_gap_um",
                        "arxiv_to_table_amplitude_ratio", "thesis_figure_to_table_amplitude_ratio")
        },
        "partition": {
            "bin_size_distribution": {n: sum(row["count"] == n for row in bin_links)
                                      for n in sorted({row["count"] for row in bin_links})},
            "bins_stable_in_all_variants": sum(row["membership_stable_in_four_alternate_scores"] for row in bin_links),
            "bins_same_without_absolute_display_gap": sum(row["matching_without_absolute_display_gap"] for row in bin_links),
            "bins_same_without_absolute_display_gap_or_torque_scale": sum(
                row["matching_without_absolute_display_gap_or_torque_scale"] for row in bin_links),
            "arxiv_minus_mean_A1_gap_um": describe([row["arxiv_minus_mean_A1_gap_um"] for row in bin_links]),
            "arxiv_minus_mean_A1_gap_um_without_absolute_display_gap": describe(
                [row["arxiv_minus_mean_A1_gap_um_without_absolute_display_gap"] for row in bin_links]),
            "thesis_fig_minus_mean_A1_gap_um": describe([row["thesis_figure_minus_mean_A1_gap_um"] for row in bin_links]),
            "error_ratio_minus_one_by_harmonic": {
                h: describe([row[f"error_ratio_minus_one_{h}"] for row in bin_links]) for h in HARMONICS
            },
            "torque_difference_in_display_error_units_by_harmonic": {
                h: describe([row[f"torque_difference_in_display_error_units_{h}"] for row in bin_links])
                for h in HARMONICS
            },
        },
    }
    return summary


def regenerate(science, centers, calibration, figures):
    figure_rows, isolated_rows = reconcile_figures(science, figures)
    save_csv("science_runs_a1.csv", science)
    save_csv("science_centering_a2.csv", centers)
    save_csv("external_calibration_a3.csv", calibration)
    save_csv("figure_bins.csv", figure_rows)
    save_csv("isolated_bin_links.csv", isolated_rows)
    bin_links, run_links = reconstruct_membership(science, figure_rows, isolated_rows)
    coverage = run_coverage(science, centers, calibration, run_links)
    save_csv("bin_membership_diagnostic.csv", bin_links)
    save_csv("per_run_coverage.csv", coverage)
    summary = summarize(science, centers, calibration, coverage, figure_rows, isolated_rows, bin_links)
    (HERE / "checks.json").write_text(json.dumps(summary, indent=2) + "\n")
