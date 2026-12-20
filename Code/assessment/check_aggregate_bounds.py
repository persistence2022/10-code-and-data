from pathlib import Path
import argparse
import csv
import numpy as np
from scipy.io import loadmat

DEFAULT = Path(__file__).resolve().parent.parent
OUTPUT = Path(__file__).resolve().with_name("aggregate_bounds.csv")
MODEL = "multilevel54"
CASES = [("A", "weightedRate"), ("C", "unitCountRate"), ("B", "equalRecordRate")]
METHODS = [(b, i) for b in ("PCA", "response_POD")
           for i in ("axis", "joint8", "axis_anchor16", "joint8_anchor16")]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def load(path, variable):
    return loadmat(path, simplify_cells=True, variable_names=[variable])[variable]


def evaluate(truth, pred, lower, upper):

    peak = truth.max()
    L = lower.max()
    check(L > 0 and peak > 0, "Expected positive lower and reference peaks")
    check(np.all(lower <= upper), "Invalid interval order")
    check(max((lower - truth).max(), (truth - upper).max()) <= 1e-8 * peak,
          "Aggregate reference exceeds interval tolerance")
    site = int(pred.argmax())
    ref_site = int(truth.argmax())
    rival = np.delete(upper, site).max()
    bf = max(0.0, ((pred - lower) / L).max(),
             ((upper - pred) / np.maximum(upper, L)).max())
    bc = max(0.0, 1 - lower[site] / rival) if rival > 0 else 0.0
    ef = np.abs(truth - pred).max() / peak
    ec = 1 - truth[site] / peak
    check(ef <= bf + 1e-8 and ec <= bc + 1e-8, "Aggregate error exceeds bound")
    return dict(reference_site=ref_site + 1, selected_site=site + 1,
                reference_member=ref_site // 24 + 1, selected_member=site // 24 + 1,
                reference_peak=peak, predicted_peak=pred.max(),
                peak_lower=L, peak_upper=upper.max(),
                BF_pct=bf * 100, BC_pct=bc * 100,
                field_error_pct=ef * 100, location_deficit_pct=ec * 100,
                both_bounds_le_5pct=int(bf <= .05 and bc <= .05))


def main(data):
    p = data / "project" / "analysis"
    ag = p / "mechanics" / "archive_aggregation"
    manifest = table(ag / "aggregation_manifest.csv")
    check(len(manifest) == len({r["record_id"] for r in manifest}) == 342,
          "Expected 342 distinct source trajectories")
    csv_files = sorted((p / "results" / "evaluation" / MODEL).glob("*/test_selected_m3.csv"))
    check(len(csv_files) == 17, "Expected 17 evaluation blocks")
    all_rows = [r for f in csv_files for r in table(f)]
    test = {(r["record_id"], r["method"], r["summary"]): r for r in all_rows}
    check(len(test) == len(all_rows) == 336 * 8, "Incorrect number of held-out selections")
    w = np.array([[float(x["manufacturer_count_raw"]) * float(x["duration_s"]),
                   float(x["duration_s"]), 1.0] for x in manifest])
    check(np.isfinite(w).all() and w.min() >= 0 and np.all(w.sum(axis=0) > 0),
          "Invalid aggregate weights")
    w /= w.sum(axis=0)

    sums = np.zeros((3, 8, 4, 5376, 2))
    n_full = 0
    for row, weights in zip(manifest, w):
        key = row["record_id"]
        full = load(p / "cache" / "truth" / MODEL / (key + ".mat"), "full")
        check(full["record_id"] == key and full["source_sha256"] == row["matrix_sha256"],
              f"Mismatched reference for {key}")
        truth = full["J"]
        check(truth.shape == (5376, 2) and np.all(truth.max(axis=0) > 0), key)
        fields = np.empty((8, 4, 5376, 2))
        fields[:, 0] = truth
        if row["is_diagnostic"] == "True":
            n_full += 1
            fields[:, 1:] = truth
        else:
            path = (p / "cache" / "cases" / "evaluation" / MODEL /
                    row["validation_block"] / "test" / (key + ".mat"))
            result = load(path, "result")
            check(result["record_id"] == key and result["source_sha256"] == row["matrix_sha256"],
                  f"Mismatched prediction for {key}")
            check(result["selected_fields"].shape == (2, 4), f"Unexpected ordering for {key}")
            for j, f in enumerate(result["selected_fields"].flat):
                record = test[key, *METHODS[j]]
                check(int(record["rank"]) == f.rank and record["m"] == "3"
                      and record["validation_block"] == row["validation_block"]
                      and int(record["selected_point"]) == f.selected_index[0]
                      and np.all(f.selected_index == f.predJ.argmax(axis=0) + 1),
                      f"Rank or site mismatch for {key}, {METHODS[j]}")
                for k, values in [("peak_lower", f.lower), ("peak_upper", f.upper),
                                  ("predicted_peak", f.predJ), ("true_peak", truth)]:
                    check(np.isclose(float(record[k]), values[:, 0].max(), rtol=1e-10, atol=1e-10),
                          f"{k} mismatch for {key}, {METHODS[j]}")
                excess = np.maximum(f.lower - truth, truth - f.upper)
                check(np.max(excess / truth.max(axis=0)) <= 1e-8, f"Inclusion failure for {key}")
                fields[j, 1:] = [f.predJ, f.lower, f.upper]
        check(np.isfinite(fields).all() and fields.min() >= 0, f"Invalid fields for {key}")
        for c in range(3):
            sums[c] += weights[c] * fields
    check(n_full == 6, "Expected six diagnostic FULL fallback records")

    archive = loadmat(ag / "aggregate_fields.mat", simplify_cells=True)
    check(np.array_equal(archive["exponents"], [3, 5]), "Unexpected exponent order")
    rows = []
    for c, (label, variable) in enumerate(CASES):

        reference = archive[variable][:, :, 1]
        gap = np.max(abs(sums[c, 0, 0] - reference) / reference.max(axis=0))
        check(gap < 1e-10, f"Aggregate reference mismatch in scenario {label}")
        print(f"{label}: max reference discrepancy / peak = {gap:.4g}")
        for j, (method, summary) in enumerate(METHODS):
            for e, m in enumerate((3, 5)):
                metrics = evaluate(*sums[c, j, :, :, e])
                rows.append(dict(scenario=label, method=method, summary=summary, m=m,
                                 rank_selection_m=3, held_out_records=336,
                                 assumed_full_diagnostics=n_full,
                                 reference_check_relative_gap=gap, **metrics))
    with OUTPUT.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} aggregate rows to {OUTPUT}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", nargs="?", type=Path, default=DEFAULT,
                        help=f"Data and Code directory, default {DEFAULT}")
    main(parser.parse_args().data)
