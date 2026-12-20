from pathlib import Path
import sys

import numpy as np
import pandas as pd


LIMITS = (1, 2, 5, 10)
SUMMARIES = ("axis", "joint8", "axis_anchor16", "joint8_anchor16")
FAMILIES = ("1.2", "2.4", "6.4")
RANKS = (1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 24, 32, 40, 48, 53, 54)
META = ["group_id", "family", "validation_block", "wind_speed"]
COST = ["package_bytes", "public_basis_amortized_bytes", "public_basis_bytes", "full_package_bytes"]
BOUNDS = ["field_bound", "control_bound"]


def require(test, message):
    if not test:
        raise ValueError(message)


def read_candidates(source):
    paths = sorted((source / "project/analysis/results/evaluation/multilevel54").glob("*/test_metrics.csv"))
    keys = ["summary", "record_id", "rank"]
    fields = keys + ["method", "m"] + META + COST + BOUNDS
    table = pd.concat(
        [pd.read_csv(p, usecols=fields, dtype={"family": str}, float_precision="round_trip")
         for p in paths], ignore_index=True
    )
    pod = table.loc[table.method == "response_POD"].set_index(keys + ["m"])
    require(pod.index.is_unique, "Duplicate candidate")
    records = pod.index.get_level_values("record_id").unique()
    require(len(records) == 336, "Expected 336 distinct records")
    grid = pd.MultiIndex.from_product([SUMMARIES, records, RANKS, (3, 5)], names=pod.index.names)
    require(len(grid) == len(pod) and grid.isin(pod.index).all(), "Incomplete set of candidate ranks")
    cubic, quintic = (pod.xs(m, level="m").sort_index() for m in (3, 5))
    require(cubic[META + COST].equals(quintic[META + COST]), "Inconsistent packets across exponents")
    data = cubic[META + COST].copy()
    for m, rows in ((3, cubic), (5, quintic)):
        for bound in BOUNDS:
            data[f"{bound}_m{m}"] = rows[bound]
    return data.reset_index()


def select(data, limit_pct):
    columns = [f"{name}_m{m}" for m in (3, 5) for name in BOUNDS]
    accepted = (data[columns] <= limit_pct / 100).all(axis=1)
    selected = data.loc[accepted].drop_duplicates(["summary", "record_id"], keep="first").copy()
    require(len(selected) == 336 * len(SUMMARIES), "Missing joint selection")
    require((selected["rank"] < 54).all(), "Full retention encountered in the sensitivity analysis")
    selected.insert(0, "common_limit_pct", limit_pct)
    selected["cost_bytes"] = selected.package_bytes + selected.public_basis_amortized_bytes
    axis = selected.loc[selected.summary == "axis"].set_index("record_id")
    selected["axis_cost_bytes"] = selected.record_id.map(axis.cost_bytes)
    selected["saving_bytes"] = selected.record_id.map(axis.package_bytes) - selected.package_bytes
    require(selected.groupby("record_id")[META + COST[1:]].nunique().eq(1).all().all(),
            "Record metadata or basis allocations differ across summaries")
    grouped = selected.groupby(["summary", "validation_block"])
    require(grouped.group_id.nunique().eq(6).all(), "Expected six groups in each block")
    require(grouped.public_basis_bytes.nunique().eq(1).all(), "Inconsistent basis size")
    require(np.allclose(grouped.public_basis_amortized_bytes.sum(), grouped.public_basis_bytes.first(),
                        rtol=0, atol=1e-6), "Incorrect allocation of shared basis bytes")
    return selected


def resampling_plan(records):
    blocks = records[["family", "wind_speed", "validation_block"]].drop_duplicates()
    blocks = blocks.sort_values(["family", "wind_speed"]).reset_index(drop=True)
    require(blocks.groupby("family").size().to_dict() == dict(zip(FAMILIES, [9, 5, 3])),
            "Expected nine normal, five fault and three parked blocks")
    require(blocks.validation_block.is_unique, "Repeated block identifier")
    rng = np.random.Generator(np.random.PCG64(2701))
    counts = np.zeros((10000, len(blocks)), dtype=np.int64)
    for _, family in blocks.groupby("family", sort=True):
        draws = rng.choice(family.index.to_numpy(), size=(len(counts), len(family)), replace=True)
        for k in family.index:
            counts[:, k] = (draws == k).sum(axis=1)
    return blocks.validation_block, counts


def summarise(records):
    blocks, counts = resampling_plan(records)
    totals, intervals = [], []
    for (limit_pct, label), part in records.groupby(["common_limit_pct", "summary"], sort=False, observed=True):
        subsets = [("all", part)]
        subsets.extend((family, part.loc[part.family == family]) for family in FAMILIES)
        subsets.append(("nonparked", part.loc[part.family != "6.4"]))
        for subset, frame in subsets:
            axis = round(frame.axis_cost_bytes.sum())
            payload = round(frame.cost_bytes.sum())
            require(axis - payload == frame.saving_bytes.sum(), "Inconsistent paired costs")
            totals.append([limit_pct, subset, label, len(frame), frame.group_id.nunique(),
                           int((frame.saving_bytes > 0).sum()), axis, payload, 100 * (axis - payload) / axis])
        costs = part.groupby("validation_block")[["axis_cost_bytes", "saving_bytes"]].sum().loc[blocks]
        axis, saved = np.rint(costs.to_numpy()).astype(np.int64).T
        estimate = 100 * saved.sum() / axis.sum()
        draws = 100 * (counts @ saved) / (counts @ axis)
        low, high = np.quantile(draws, [0.025, 0.975], method="linear")
        intervals.append([limit_pct, label, estimate, low, high])
    cols = ["common_limit_pct", "DLC_or_subset", "summary", "n_records", "n_groups",
            "records_cheaper_than_Axis", "axis_total_bytes", "total_bytes", "aggregate_saving_vs_Axis_pct"]
    ci_cols = ["common_limit_pct", "summary", "aggregate_saving_vs_Axis_pct", "lower_95_pct", "upper_95_pct"]
    return pd.DataFrame(totals, columns=cols), pd.DataFrame(intervals, columns=ci_cols)


def main(source, output):
    data = read_candidates(source)
    records = pd.concat([select(data, limit) for limit in LIMITS], ignore_index=True)
    records["summary"] = pd.Categorical(records.summary, categories=SUMMARIES, ordered=True)
    records = records.sort_values(["common_limit_pct", "summary", "record_id"])
    totals, intervals = summarise(records)
    output.mkdir(parents=True, exist_ok=True)
    for name, frame in (("selections", records), ("totals", totals), ("intervals", intervals)):
        frame.to_csv(output / f"dual_tolerance_{name}.csv", index=False, float_format="%.12g", lineterminator="\n")


if __name__ == "__main__":
    location = Path(__file__).resolve().parent
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else location.parent,
         Path(sys.argv[2]) if len(sys.argv) > 2 else location)
