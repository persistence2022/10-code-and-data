"""Location guarantees for multistation response-POD packets at cubic ranks."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import product
from pathlib import Path
import math

import numpy as np

from spatial_decisions import TOL, arrays, read, write

SUMMARIES = ("axis", "joint8", "axis_anchor16", "joint8_anchor16")
FRACTION = 1 - TOL
POINTS = (154, 1003)


def members(mask):
    return np.flatnonzero(mask.reshape(-1, 24).any(axis=1)) + 1


def identifiers(numbers):
    return " ".join(map(str, numbers))


def point_tests(lower, upper):
    rival = np.full_like(upper, upper.max())
    j = upper.argmax()
    rival[j] = np.delete(upper, j).max(initial=0)
    deficit = np.maximum(0., 1 - np.divide(lower, rival, out=np.ones_like(lower), where=rival > 0))
    return lower >= FRACTION * rival, upper >= FRACTION * lower.max(), deficit


def subset_tests(lower, upper, inside, fraction):
    outside = upper[~inside].max(initial=0)
    return lower[inside].max() >= fraction * outside, upper[inside].max() >= fraction * lower.max()


def enumerate_boxes():
    intervals = [(lo, hi) for lo in range(3) for hi in range(lo, 3)]
    totals = []
    for size in range(1, 5):
        masks = np.array(list(product((False, True), repeat=size))[1:])
        corners = np.array(list(product((0, 1), repeat=size)))
        cases = 0
        for box in product(intervals, repeat=size):
            lower, upper = np.array(box).T
            vertices = lower + corners * (upper - lower)
            peaks = vertices.max(axis=1)
            best = np.stack([vertices[:, mask].max(axis=1) for mask in masks])
            for tolerance in (0, .05, .5, .9):
                hit = best >= (1 - tolerance) * peaks
                oracle = np.stack([hit.all(axis=1), hit.any(axis=1)], axis=1)
                tests = [subset_tests(lower, upper, mask, 1 - tolerance) for mask in masks]
                if not np.array_equal(oracle, tests):
                    raise ValueError(box)
                cases += len(masks)
        totals.append(dict(points=size, boxes=len(intervals)**size, subsets_per_box=len(masks),
                           tolerances=4, subset_cases=cases))
    return totals


def scales(record, block, summary, field, metric, truth):
    lower, upper = field.lower[:, 1], field.upper[:, 1]
    p = int(field.selected_index[1]) - 1
    if p != field.predJ[:, 1].argmax() or not ((lower <= truth).all() and (truth <= upper).all()):
        raise ValueError(record)
    row = dict(record=record, block=block, summary=summary, rank=int(field.rank),
               point=p + 1, end=p // 12 + 1, member=p // 24 + 1,
               field_pass=int(float(metric["field_bound"]) <= TOL))
    hits = point_tests(lower, upper)[0]
    for label, n in (("point", 1), ("end", 12), ("member", 24)):
        inside = np.arange(len(lower)) // n == p // n
        passed, _ = subset_tests(lower, upper, inside, FRACTION)
        lo = lower[inside].max()
        hi = upper[~inside].max(initial=0)
        row[label + "_lower"] = f"{lo:.12g}"
        row[label + "_rival_upper"] = f"{hi:.12g}"
        row[label + "_bound_pct"] = f"{100 * max(0, 1 - lo / hi) if hi > 0 else 0:.8f}"
        row[label + "_pass"] = int(passed)
        row[label + "_contains_fixed_point"] = int(hits[inside].any())
        row[label + "_observed_loss_pct"] = f"{100 * (1 - truth[inside].max() / truth.max()):.8f}"
    if not (row["point_pass"] <= row["end_pass"] <= row["member_pass"]):
        raise ValueError(record)
    if row["point_pass"] != (float(metric["control_bound"]) <= TOL):
        raise ValueError(record)
    return row


def exposure(summary, omitted, values):
    truth, pred, lower, upper = values
    if not ((lower <= truth).all() and (truth <= upper).all()):
        raise ValueError(summary)
    sure, possible, bound = point_tests(lower, upper)
    cosine = math.cos(math.pi / 12)**5
    p = pred.argmax()
    row = dict(summary=summary, omitted=omitted, selected=p + 1, reference=truth.argmax() + 1,
               observed_loss_pct=f"{100 * (1 - truth[p] / truth.max()):.8f}",
               guaranteed_points=identifiers(np.flatnonzero(sure) + 1),
               possible_points=identifiers(np.flatnonzero(possible) + 1),
               possible_members=identifiers(members(possible)),
               continuous_candidates=identifiers(members(upper >= FRACTION * lower.max() * cosine)),
               continuous_candidates_full=identifiers(members(truth >= FRACTION * truth.max() * cosine)))
    for j in (*POINTS, 52, 973):
        row[f"grid_bound_{j}_pct"] = f"{100 * bound[j - 1]:.8f}"
        row[f"continuous_bound_{j}_pct"] = f"{100 * (1 - (1 - bound[j - 1]) * cosine):.8f}"
    return row


def main(root):
    base = root / "project/analysis"
    out = root / "assessment"
    manifest = read(base / "mechanics/archive_aggregation/aggregation_manifest.csv")
    blocks = sorted({r["validation_block"] for r in manifest if r["is_diagnostic"] == "False"})
    ranks, metrics, anchors = {}, {}, {}
    for block in blocks:
        folder = base / "results/evaluation/multilevel54" / block
        for r in read(folder / "test_selected_m3.csv"):
            if r["method"] == "response_POD" and r["m"] == "3":
                ranks[r["record_id"], r["summary"]] = int(r["rank"])
        for r in read(folder / "test_metrics.csv"):
            if r["method"] == "response_POD" and r["m"] == "5":
                metrics[r["record_id"], r["summary"], int(r["rank"])] = r
    if (len(manifest), len(blocks), len(ranks)) != (342, 17, 336 * 4):
        raise ValueError("Unexpected evaluation design")
    stack = np.zeros((18, 4, 4, 5376))
    decisions = []
    for r in manifest:
        record = r["record_id"]
        weight = float(r["duration_s"]) * float(r["manufacturer_count_raw"])
        truth = arrays(base / "cache/truth/multilevel54", r, "full")["J"][:, 1]
        if r["is_diagnostic"] == "True":
            stack[-1] += weight * truth
            continue
        block = r["validation_block"]
        folder = base / "cache/cases/evaluation/multilevel54" / block / "test"
        case = arrays(folder, r, "result")
        ids = tuple(map(int, case["anchor_indices"]))
        if len(set(ids)) != 16 or ids != anchors.setdefault(block, ids):
            raise ValueError(block)
        for i, name in enumerate(SUMMARIES):
            field = case["selected_fields"][1, i]
            rank = ranks[record, name]
            if field.rank != rank:
                raise ValueError(record)
            decisions.append(scales(record, block, name, field, metrics[record, name, rank], truth))
            stack[blocks.index(block), i] += weight * np.stack(
                [truth, field.predJ[:, 1], field.lower[:, 1], field.upper[:, 1]])
    totals = stack.sum(axis=0)
    allocation = []
    for k, block in enumerate(blocks + ["exact"]):
        ids = anchors.get(block, ())
        row = dict(block=block, anchors=identifiers(ids))
        for j in POINTS:
            row[f"anchor_{j}"] = int(j in ids)
            row[f"share_{j}_pct"] = f"{100 * stack[k, 0, 0, j - 1] / totals[0, 0, j - 1]:.10f}"
        allocation.append(row)
    comparisons, spectra = [], []
    dual = {r["summary"]: int(r["total_bytes"]) for r in read(out / "dual_tolerance_totals.csv")
            if r["common_limit_pct"] == "5" and r["DLC_or_subset"] == "all"}
    dual_ranks = {(r["record_id"], r["summary"]): int(r["rank"])
                  for r in read(out / "dual_tolerance_selections.csv") if r["common_limit_pct"] == "5"}
    for i, name in enumerate(SUMMARIES):
        spectra.append(exposure(name, "none", totals[i]))
        for k, block in enumerate(blocks):
            spectra.append(exposure(name, block, np.delete(stack[:, i], k, axis=0).sum(axis=0)))
        subset = [r for r in decisions if r["summary"] == name]
        row = dict(summary=name)
        for rule, source in (("axis", "axis"), ("anchored", "axis_anchor16"), ("own", name)):
            groups = defaultdict(list)
            costs = []
            for d in subset:
                record = d["record"]
                m = metrics[record, name, ranks[record, source]]
                groups[m["group_id"]].append(max(float(m["field_bound"]), float(m["control_bound"])) <= TOL)
                costs.append(float(m["package_bytes"]) + float(m["public_basis_amortized_bytes"]))
            if len(groups) != 102:
                raise ValueError(name)
            row[rule + "_rank_records"] = sum(sum(g) for g in groups.values())
            row[rule + "_rank_groups"] = sum(map(all, groups.values()))
            row[rule + "_rank_bytes"] = round(math.fsum(costs))
        dual_cost = []
        for d in subset:
            record = d["record"]
            start = ranks[record, "axis_anchor16"]
            common = dual_ranks[record, "axis_anchor16"]
            fixed = metrics[record, name, start]
            joint = metrics[record, name, common]
            d["anchored_cubic_rank"] = start
            d["fixed_field_pass"] = int(float(fixed["field_bound"]) <= TOL)
            d["fixed_point_pass"] = int(float(fixed["control_bound"]) <= TOL)
            d["anchored_dual_rank"] = common
            d["dual_rank"] = dual_ranks[record, name]
            dual_cost.append(float(joint["package_bytes"]) + float(joint["public_basis_amortized_bytes"]))
        row["at_anchored_dual_rank_bytes"] = round(math.fsum(dual_cost))
        row["dual_rank_bytes"] = dual[name]
        for label in ("point", "end", "member"):
            row[label + "_pass"] = sum(r[label + "_pass"] for r in subset)
            row[label + "_and_field_pass"] = sum(r[label + "_pass"] * r["field_pass"] for r in subset)
        comparisons.append(row)
    write(out / "location_scales.csv", decisions)
    write(out / "packet_comparison.csv", comparisons)
    write(out / "anchor_coverage.csv", allocation)
    write(out / "packet_exposure.csv", spectra)
    write(out / "subset_boxes.csv", enumerate_boxes())


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path, default=Path.cwd())
    main(parser.parse_args().root)

