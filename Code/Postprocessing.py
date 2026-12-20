import csv
import json
import statistics as stat
import sys
from collections import Counter
from pathlib import Path

MODELS = ("single6", "multilevel54")
TOL = 1e-10


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def records(rows, n):
    ids = {r["record_id"] for r in rows}
    require(len(ids) == len(rows) == n, f"Expected {n} distinct trajectories")
    return ids


def check_design(rows):
    ids = records(rows, 336)
    require(len({r["validation_block"] for r in rows}) == 17, "Expected 17 blocks")
    groups = Counter(r["group_id"] for r in rows)
    require(len(groups) == 102, "Expected 102 associated groups")
    require(set(groups.values()) == {3, 4}, "Expected three or four records per group")
    return ids


def median_by_group(rows, key):

    counts = Counter(r["group_id"] for r in rows)
    mass = 0
    for row in sorted(rows, key=key):
        mass += 12 // counts[row["group_id"]]
        if 2 * mass >= 12 * len(counts):
            return key(row)
    raise ValueError("No weighted median")


def location_summary(rows):
    records(rows, 342)
    exact = [r for r in rows if r["same_control_point"] == "1"]
    changed = [r for r in rows if r["same_control_member"] == "0"]
    within_member = [
        r for r in rows
        if r["same_control_member"] == "1" and r["same_control_point"] == "0"
    ]
    require(len(within_member) + len(exact) + len(changed) == 342,
            "Incomplete classification of controlling locations")
    deficits = [float(r["single_control_deficit_in_multi_field"]) for r in changed]
    return {
        "point_agreement": len(exact),
        "same_member_different_point": len(within_member),
        "different_member": len(changed),
        "within_five_percent_if_different_member": sum(d <= 0.05 for d in deficits),
        "deficit_median_if_different_member_pct": 100 * stat.median(deficits),
    }


def concentration(rows):
    records(rows, 342)
    points = {(r["target_point"], r["target_member"]) for r in rows}
    require(points == {("1003", "42")}, "Comparison requires point 1003 on member 42")
    key = "weighted_contribution_fraction"
    shares = sorted((float(r[key]) for r in rows), reverse=True)
    require(min(shares) >= 0 and abs(sum(shares) - 1) < TOL, "Invalid contributions")
    normal = [r for r in rows if r["dlc"] == "1.2"]
    return {
        "point": 1003,
        "counts": [
            next(n for n in range(1, len(rows) + 1) if sum(shares[:n]) >= target)
            for target in (0.50, 0.90, 0.95)
        ],
        "shares": [sum(shares[:n]) * 100 for n in (1, 5, 20)],
        "normal_fraction": sum(float(r[key]) for r in normal),
        "speeds_fraction": sum(
            float(r[key]) for r in normal if r["wind_speed_label"] in {"20", "16", "18"}
        ),
    }


def calibrated_ranks(rows):
    output = {}
    for method in ("PCA", "response_POD"):
        for model in MODELS:
            selected = [
                r for r in rows
                if r["model"] == model and r["method"] == method and r["selected"] == "1"
            ]
            require(len(selected) == len({r["fold_id"] for r in selected}) == 17,
                    "Expected one selection per fold")
            output[f"{method} {model}"] = dict(Counter(r["rank"] for r in selected))
    return output


def times(rows):
    quantities = (
        "receiver_seconds",
        "encoder_seconds",
        "sequential_encoder_seconds",
        "sequential_receiver_seconds",
        "source_rank_search_kernels_seconds",
    )
    output = {k: median_by_group(rows, lambda r: float(r[k])) for k in quantities}

    def ratio(row):
        return float(row[quantities[-1]]) / float(row[quantities[0]])

    output["paired_ratio_screen_to_selected_receive"] = median_by_group(rows, ratio)
    return output


def paired_bounds(rows):
    groups = sorted({r["group_id"] for r in rows})
    effects = {}
    for target in ("field", "control"):
        for term in ("information", "selection", "total"):
            column = f"{target}_{term}_effect"
            values = [float(r[column]) for r in rows]
            effects[column] = {
                "positive": sum(v > TOL for v in values),
                "negative": sum(v < -TOL for v in values),
                "group_mean": stat.mean(
                    stat.mean(float(r[column]) for r in rows if r["group_id"] == group)
                    for group in groups
                ),
            }

    def pair(row):
        return row["m5_fixed_axis_rank_certified"] + row["m5_own_m3_rank_certified"]

    return {
        "rank": effects,
        "exp5_pairs": dict(Counter(pair(r) for r in rows)),
        "rank_reduction_loss": dict(
            Counter(pair(r) for r in rows if int(r["rank_reduction"]) > 0)
        ),
    }


def analyze(project):
    mechanics = project / "analysis/mechanics/archive_aggregation"
    evaluation = project / "analysis/figures_formal/results/evaluation"
    matched = project / "extensions/matched_rank/results"
    metrics = read_table(mechanics / "all_record_recovery_metrics.csv")
    fractions = read_table(mechanics / "record_contributions.csv")
    energy = read_table(evaluation / "F06_calibrated_energy_data_locked_decisions.csv")
    costs = read_table(evaluation / "F07_actual_cost_data_source_search_records.csv")
    bounds = read_table(matched / "paired_information_selection_decomposition_records.csv")
    output = {}
    for m in ("3", "5"):
        histories = [r for r in metrics if r["m"] == m]
        output[m] = location_summary(histories)
        for model in MODELS:
            rows = [r for r in fractions if r["m"] == m and r["model"] == model]
            require(records(rows, 342) == records(histories, 342), "Unmatched locations")
            output[m][model] = concentration(rows)
    output["energy"] = calibrated_ranks(energy)
    selected = [
        r for r in bounds
        if r["method"] == "response_POD" and r["model"] == "multilevel54"
        and r["summary"] == "joint8_anchor16"
    ]
    ids = check_design(selected)
    output["times"] = {}
    for model in MODELS:
        rows = [
            r for r in costs
            if r["method"] == "response_POD" and r["summary"] == "axis"
            and r["model"] == model
        ]
        require(check_design(rows) == ids, "Unmatched timing and rank data")
        output["times"][model] = times(rows)
    output.update(paired_bounds(selected))
    return output


if __name__ == "__main__":
    base = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
    print(json.dumps(analyze(base / "project"), indent=2))
