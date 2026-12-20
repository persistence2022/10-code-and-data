from argparse import ArgumentParser
import csv
from pathlib import Path

import numpy as np
from scipy.io import loadmat


TOL = 0.05
PACKETS = {"axis": (0, "axis"), "jplus": (3, "joint8_anchor16")}


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        out = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def arrays(folder, row, key):
    path = folder / (row["record_id"] + ".mat")
    value = loadmat(path, simplify_cells=True, variable_names=[key])[key]
    if value["record_id"] != row["record_id"] or value["source_sha256"] != row["matrix_sha256"]:
        raise ValueError(path)
    return value


def aggregate(base, manifest):
    selections = {(r["record_id"], r["summary"]): int(r["rank"])
                  for path in (base / "results/evaluation/multilevel54").glob("*/test_selected_m3.csv")
                  for r in read(path) if r["method"] == "response_POD" and r["m"] == "3"}
    weights = np.array([float(r["manufacturer_count_raw"]) * float(r["duration_s"]) for r in manifest])
    if not (np.isfinite(weights).all() and weights.min() >= 0 and weights.sum() > 0):
        raise ValueError("Invalid exposure weights")
    truth = np.zeros(5376)
    endpoints = {name: np.zeros((2, truth.size)) for name in PACKETS}
    for row, weight in zip(manifest, weights / weights.sum()):
        full = arrays(base / "cache/truth/multilevel54", row, "full")["J"][:, 1]
        truth += weight * full
        if row["is_diagnostic"] == "True":
            for values in endpoints.values():
                values += weight * full
            continue
        folder = base / "cache/cases/evaluation/multilevel54" / row["validation_block"] / "test"
        fields = arrays(folder, row, "result")["selected_fields"]
        for name, (column, summary) in PACKETS.items():
            field = fields[1, column]
            if field.rank != selections[row["record_id"], summary]:
                raise ValueError(row["record_id"])
            endpoints[name] += weight * np.stack([field.lower[:, 1], field.upper[:, 1]])
    if not np.isfinite(truth).all() or truth.max() <= 0:
        raise ValueError("Invalid aggregate demand")
    return truth, endpoints


def near_peak(truth, endpoints, output):
    deficit = 1 - truth / truth.max()
    points = [dict(point=i + 1, member=i // 24 + 1, deficit_pct=f"{100 * value:.8f}",
                   reference=int(value <= TOL)) for i, value in enumerate(deficit)]
    for name, (lower, upper) in endpoints.items():
        if not ((lower <= truth).all() and (truth <= upper).all()):
            raise ValueError(name)
        rival = np.full_like(upper, upper.max())
        j = upper.argmax()
        rival[j] = np.delete(upper, j).max()
        bound = np.maximum(0, 1 - lower / rival)
        guaranteed = lower >= (1 - TOL) * rival
        possible = upper >= (1 - TOL) * lower.max()
        for i, row in enumerate(points):
            row[name + "_bound_pct"] = f"{100 * bound[i]:.8f}"
            row[name + "_guaranteed"] = int(guaranteed[i])
            row[name + "_possible"] = int(possible[i])
    members = np.flatnonzero(truth.reshape(-1, 24).max(axis=1) >= (1 - TOL) * truth.max())
    peaks = [points[24 * m + truth[24 * m:24 * (m + 1)].argmax()] for m in members]
    write(output / "exposure_points.csv", points)
    write(output / "exposure_member_peaks.csv", sorted(peaks, key=lambda row: deficit[row["point"] - 1]))


def queries(path, manifest, output):
    records = sorted(r["record_id"] for r in manifest if r["is_diagnostic"] == "False"
                     and int(r["local_seed"]) == 1)
    rows = read(path)
    tests = {(r["record"], int(r["directions"]), float(r["rotation_deg"]), int(r["m"])): r
             for r in rows}
    if len(records) != 56 or len(tests) != len(rows) or len(rows) != 10 * len(records):
        raise ValueError("Unexpected query design")
    settings = {"rotation": [(12, 22.5), (12, 45.0)], "refinement": [(24, 0), (48, 0)]}
    details, totals = [], []
    for change, pair in settings.items():
        summary = dict(change=change, records=len(records), queries=4 * len(records))
        for key in records:
            group = [tests[key, n, angle, m] for n, angle in pair for m in (3, 5)]
            counts = dict(
                observed_grid=sum(max(float(r["field_error"]), float(r["location_deficit"])) <= TOL
                                  for r in group),
                certified_grid=sum(max(float(r["field_bound"]), float(r["location_bound"])) <= TOL
                                   for r in group),
                certified_continuous_location=sum(float(r["continuous_location_bound"]) <= TOL
                                                  for r in group))
            details.append(dict(change=change, record=key, queries=len(group), **counts))
            for name, count in counts.items():
                for col, increment in [(name + "_queries", count), (name + "_records", int(count == len(group)))]:
                    summary[col] = summary.get(col, 0) + increment
        totals.append(summary)
    write(output / "query_records.csv", details)
    write(output / "query_record_totals.csv", totals)


def main(root, output):
    base = root / "project/analysis"
    manifest = read(base / "mechanics/archive_aggregation/aggregation_manifest.csv")
    if len(manifest) != 342 or len({r["record_id"] for r in manifest}) != len(manifest):
        raise ValueError("Expected 342 distinct records")
    output.mkdir(parents=True, exist_ok=True)
    near_peak(*aggregate(base, manifest), output)
    queries(root / "query_blocks/axis_queries.csv", manifest, output)


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("root", type=Path, nargs="?", default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    main(args.root, args.output or args.root / "assessment")

