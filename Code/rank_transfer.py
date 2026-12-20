import argparse
import csv
import math
from collections import Counter, defaultdict
from pathlib import Path


def write_rows(target, rows):
    with target.open("w", newline="", encoding="utf-8") as file:
        table = csv.DictWriter(file, fieldnames=list(rows[0]))
        table.writeheader()
        table.writerows(rows)


def read_multistation_pod(project):
    files = sorted((project / "analysis" / "results" / "evaluation" /
                    "multilevel54").glob("*/test_metrics.csv"))
    by_record = defaultdict(dict)
    groups = {}
    if len(files) != 17:
        raise ValueError("Expected 17 multistation test blocks")
    for path in files:
        with path.open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle):
                if (row["method"] != "response_POD" or
                        row["summary"] not in {"axis", "joint8_anchor16"}):
                    continue
                record = row["record_id"]
                if row["role"] != "test" or row["model"] != "multilevel54":
                    raise ValueError("Unexpected model or fold role")
                group = (row["group_id"], row["validation_block"])
                if groups.setdefault(record, group) != group:
                    raise ValueError("Inconsistent group or block")
                key = row["summary"], int(row["rank"]), int(row["m"])
                if key in by_record[record]:
                    raise ValueError("Repeated trajectory and method combination")
                by_record[record][key] = tuple(float(row[q]) for q in
                    ("field_bound", "control_bound", "field_error", "control_deficit"))
    if len(groups) != 336 or len(set(groups.values())) != 102:
        raise ValueError("Incomplete evaluation population")
    return by_record, groups


def transitions(by_record, groups):
    paired, grouped = [], defaultdict(list)
    ranks = (1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 24, 32, 40, 48, 53, 54)
    refined = "joint8_anchor16"
    tol = 0.05
    for record, values in sorted(by_record.items()):
        if len(values) != 4 * len(ranks):
            raise ValueError("Incomplete rank grid")
        group, block = groups[record]

        def select(interface, exponent):
            return next((k for k in ranks[:-1] if
                         max(values[interface, k, exponent][:2]) <= tol), 54)

        def certificate(interface, rank):
            return rank < 54 and max(values[interface, rank, 5][:2]) <= tol

        common = select("axis", 3)
        own = select(refined, 3)
        reselection = select(refined, 5)
        if not (own <= common < 54):
            raise ValueError("Expected nested cubic certification below full rank")
        field, location, error, deficit = values[refined, own, 5]
        common_ok = certificate(refined, common)
        own_ok = certificate(refined, own)
        cause = ("both" if field > tol and location > tol else
                 "field" if field > tol else "location" if location > tol else "none")
        transition = ("retained" if common_ok and own_ok else
                      "lost" if common_ok else "gained" if own_ok else "neither")
        paired.append(dict(record_id=record, group=group, block=block,
                           axis_cubic_rank=common, refined_cubic_rank=own,
                           refined_quintic_rank=reselection,
                           common_rank_certified=int(common_ok),
                           own_rank_certified=int(own_ok),
                           transition=transition,
                           own_field_bound=field, own_location_bound=location,
                           own_bounds_exceeding_target=cause,
                           own_field_error=error, own_location_deficit=deficit))
        grouped[group].append((certificate("axis", common), common_ok,
                               own_ok, certificate(refined, reselection)))
    table = Counter((r["refined_cubic_rank"] < r["axis_cubic_rank"], r["transition"],
                     r["own_bounds_exceeding_target"]) for r in paired)
    counts = [dict(rank_reduced=int(reduced), transition=state,
                   own_bounds_exceeding_target=cause, trajectories=count)
              for (reduced, state, cause), count in sorted(table.items())]
    methods = ("axis", "refined_common", "refined_own", "refined_reselected")
    group_rows = [dict(group=g, **{name: int(all(r[i] for r in rows))
                                   for i, name in enumerate(methods)})
                  for g, rows in sorted(grouped.items())]
    return paired, counts, group_rows


def angular_budgets():

    out = []
    target = 0.05
    for m in (3, 5):
        for n in range(4, 50, 2):
            beta = math.cos(math.pi/n)**(-m)
            budget = 1 - (1-target)*beta
            out.append(dict(exponent=m, angles_per_end=n, peak_factor=beta,
                            continuous_target=target, feasible=int(budget >= 0),
                            maximum_sampled_bound=budget if budget >= 0 else "",
                            continuous_bound_at_sampled_5pct=1-(1-target)/beta))
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    pairs, counts, group_rows = transitions(*read_multistation_pod(args.project))
    args.output.mkdir(parents=True, exist_ok=False)
    write_rows(args.output/"rank_pairs.csv", pairs)
    write_rows(args.output/"transition_counts.csv", counts)
    write_rows(args.output/"group_certification.csv", group_rows)
    write_rows(args.output/"angular_budgets.csv", angular_budgets())
