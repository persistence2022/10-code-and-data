from argparse import ArgumentParser
from pathlib import Path

import numpy as np

from spatial_decisions import PACKETS, TOL, arrays, read, write


def exposure(root):
    base = root / "project/analysis"
    data = read(base / "mechanics/archive_aggregation/aggregation_manifest.csv")
    if len(data) != 342 or len({row["record_id"] for row in data}) != len(data):
        raise ValueError("Expected 342 distinct histories")
    col, summary = PACKETS["jplus"]
    ranks = {r["record_id"]: int(r["rank"])
             for f in (base / "results/evaluation/multilevel54").glob("*/test_selected_m3.csv")
             for r in read(f) if r["method"] == "response_POD" and r["m"] == "3"
             and r["summary"] == summary}
    blocks = {}
    for row in data:
        key = row["record_id"]
        weight = float(row["manufacturer_count_raw"]) * float(row["duration_s"])
        if not np.isfinite(weight) or weight < 0:
            raise ValueError(key)
        v = arrays(base / "cache/truth/multilevel54", row, "full")["J"][:, 1]
        if row["is_diagnostic"] == "True":
            lwr, upr, block = v, v, None
        else:
            block = row["validation_block"]
            folder = base / "cache/cases/evaluation/multilevel54" / block / "test"
            field = arrays(folder, row, "result")["selected_fields"][1, col]
            if field.rank != ranks[key]:
                raise ValueError(key)
            lwr, upr = field.lower[:, 1], field.upper[:, 1]
        if block not in blocks:
            blocks[block] = np.zeros((3, 5376))
        blocks[block] += weight * np.stack([v, lwr, upr])
    if len(blocks) != 18 or None not in blocks or len(ranks) != 336:
        raise ValueError("Unexpected block or rank count")
    return blocks


def ids(mask):
    return " ".join(str(i + 1) for i in np.flatnonzero(mask))


def omission_rows(blocks):
    results = []
    for omit in ["none"] + sorted(b for b in blocks if b is not None):
        v, lwr, upr = sum(a for key, a in blocks.items() if key != omit)
        if not (np.isfinite(upr).all() and (lwr <= v).all() and (v <= upr).all() and v.max() > 0):
            raise ValueError(omit)
        j = upr.argmax()
        rival = np.full_like(v, upr[j])
        rival[j] = np.delete(upr, j).max()
        ref = v >= (1 - TOL) * v.max()
        inner = lwr >= (1 - TOL) * rival
        outer = upr >= (1 - TOL) * lwr.max()
        if (inner & ~ref).any() or (ref & ~outer).any():
            raise ValueError(omit)
        row = dict(omitted=omit, reference_peak=v.argmax() + 1, guaranteed_points=ids(inner),
                   possible_points=ids(outer), reference_points=ids(ref),
                   possible_members=ids(outer.reshape(-1, 24).any(axis=1)),
                   reference_members=ids(ref.reshape(-1, 24).any(axis=1)))
        for point in (154, 1003):
            k = point - 1
            bound = max(0, 1 - lwr[k] / rival[k]) if rival[k] > 0 else 0
            row[f"bound{point}_pct"] = f"{100 * bound:.8f}"
            row[f"loss{point}_pct"] = f"{100 * (1 - v[k] / v.max()):.8f}"
        results.append(row)
    return results


def directions(root):
    data = read(root / "query_blocks/axis_queries.csv")
    costs = read(root / "query_blocks/planned_direction_costs.csv")
    tests = {(r["record"], float(r["rotation_deg"]), int(r["m"])): r
             for r in data if int(r["directions"]) == 12}
    if len(costs) != 56 or len({c["record"] for c in costs}) != 56 or len(tests) != 336:
        raise ValueError("Unexpected number of direction queries")
    rows = []
    for cost in costs:
        key = cost["record"]
        passed = []
        extra = 0
        for angle, label in [(0, "0"), (22.5, "22_5"), (45, "45")]:
            pair = [tests[key, angle, m] for m in (3, 5)]
            values = [float(r[k]) for r in pair for k in ("field_bound", "location_bound")]
            if not np.isfinite(values).all() or min(values) < 0:
                raise ValueError(key)
            passed.append(int(max(values) <= TOL))
            if not passed[-1]:
                extra += int(cost["bytes_" + label + "_deg"])
        axis = float(cost["axis_bytes_incl_basis"])
        rows.append(dict(record=key, block=cost["fold"], original=passed[0], rot22_5=passed[1],
                         rot45=passed[2], both_rotations=min(passed[1:]), all_three=min(passed),
                         extra_pairs=3-sum(passed), extra_bytes=extra,
                         axis_bytes=cost["axis_bytes_incl_basis"],
                         axis_plus_fields_bytes=f"{axis + extra:.9f}",
                         planned_bytes=cost["planned_bytes"]))
    return rows


def main(root, output):
    output.mkdir(parents=True, exist_ok=True)
    write(output / "exposure_omissions.csv", omission_rows(exposure(root)))
    write(output / "direction_coverage.csv", directions(root))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("root", type=Path, nargs="?", default=Path(__file__).resolve().parents[1])
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    main(args.root, args.output or args.root / "assessment")
