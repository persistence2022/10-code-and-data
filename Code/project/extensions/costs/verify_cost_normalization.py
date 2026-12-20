from pathlib import Path

def project_source_path(value):

    import re
    current = Path(__file__).resolve()
    project = next(p for p in current.parents if (p / 'code' / 'run_reproduction.m').is_file())
    raw = str(value).replace('\\', '/')
    markers = ('analysis/', 'extensions/', 'partition/', 'pilot/', 'recovery/', 'Submission Materials/')
    for marker in markers:
        if marker in raw:
            path = project / raw[raw.index(marker):]
            if not path.is_file():
                raise FileNotFoundError(path)
            return path
    path = Path(value)
    if not path.resolve().is_relative_to(project):
        raise ValueError('Source is outside the delivered project tree: ' + str(value))
    return path


from datetime import datetime, timezone
import csv
import hashlib
import json
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
BASE = ROOT.parent.parent / "analysis"
OUT = ROOT / "results"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def weights(v):
    return 1 / v.groupby("group_id")["group_id"].transform("size").to_numpy() / v.group_id.nunique()


def quantile(x, w, p):
    order = np.argsort(x, kind="stable")
    values = np.asarray(x)[order]
    mass = np.cumsum(w[order]) / np.sum(w)
    return values[np.searchsorted(mass, p - 8 * np.finfo(float).eps)]


sources = pd.read_csv(OUT / "input_code_sha256.csv")
for row in sources.itertuples(index=False):
    assert sha(project_source_path(row.path)) == row.sha256
p_path = BASE / "postprocess/results/evaluation/selected_records_primary_sensitivity.csv"
e_path = BASE / "energy_only_baseline/results/evaluation/energy_only_records.csv"
p = pd.read_csv(p_path)
p = p.loc[(p.analysis == "m3_primary") & (p.m == 3) & np.isclose(p.tolerance, .05)].copy()
e = pd.read_csv(e_path)
r = pd.read_csv(OUT / "cost_selected_normalized.csv")
s = pd.read_csv(OUT / "cost_summary.csv")
cross = pd.read_csv(OUT / "cost_cross_model_pairs.csv")
cs = pd.read_csv(OUT / "cost_cross_model_summary.csv")
assert len(p) == 5376 and len(r) == 6720 and len(s) == 20 and len(cross) == 3360
max_rel_error = 0.
compared = 0


def check(actual, expected, label):
    global max_rel_error, compared
    a = np.asarray(actual, dtype=float)
    b = np.asarray(expected, dtype=float)
    assert a.shape == b.shape, label
    assert np.array_equal(np.isnan(a), np.isnan(b)), label
    finite = ~np.isnan(b)
    err = np.abs(a[finite] - b[finite]) / np.maximum(1., np.abs(b[finite]))
    if err.size:
        max_rel_error = max(max_rel_error, float(err.max()))
    assert np.all(err < 3e-12), (label, err.max())
    compared += int(finite.sum())


for key, part in r.groupby(["model", "method", "interface"], sort=True):
    model, method, interface = key
    base = p.loc[(p.model == model) & (p.method == method) & (p.summary == ("axis" if interface == "energy_only" else interface))].set_index("record_id").loc[part.record_id]
    if interface == "energy_only":
        eng = e.loc[(e.model == model) & (e.method == method)].set_index("record_id").loc[part.record_id]
        measured = eng.energy_only_package_bytes.to_numpy() + eng.public_basis_amortized_bytes.to_numpy()
        ranks = eng["rank"].to_numpy()
        certify = np.full(len(part), np.nan)
        actual = (ranks < eng.dimension.to_numpy()) & (eng.m3_field_error.to_numpy() <= .05) & (eng.m3_control_deficit.to_numpy() <= .05)
    else:
        measured = base.package_bytes.to_numpy() + base.deployment_shared_basis_amortized_bytes.to_numpy()
        ranks = base["rank"].to_numpy()
        certify = (ranks < base.dimension.to_numpy()) & (base.field_bound.to_numpy() <= .05) & (base.control_bound.to_numpy() <= .05)
        actual = (ranks < base.dimension.to_numpy()) & (base.field_error.to_numpy() <= .05) & (base.control_deficit.to_numpy() <= .05)
    check(part.measured_bytes, measured, str(key))
    check(part["rank"], ranks, "ranks unchanged")
    check(part.certified_compression, certify, "certification unchanged")
    check(part.actual_pass_compression, actual, "observed pass unchanged")
    for output, source in [("ratio_FULL", "full_package_bytes"), ("ratio_ZIP", "zip_package_bytes"), ("ratio_structural48", "nullspace_package_bytes")]:
        check(part[output], measured / base[source].to_numpy(), output)
    check(part.bytes_per_second, measured / base.duration_s.to_numpy(), "bytes per second")
    check(part.retained_fraction, ranks / base.dimension.to_numpy(), "retained fraction")
    w = weights(part)
    row = s.loc[(s.model == model) & (s.method == method) & (s.interface == interface)].iloc[0]
    for field in ["ratio_FULL", "ratio_ZIP", "ratio_structural48", "measured_bytes", "bytes_per_second", "retained_fraction", "rank"]:
        values = part[field].to_numpy()
        if np.all(np.isnan(values)):
            expected = [np.nan] * 3
        else:
            expected = [float(np.dot(w, values)), quantile(values, w, .5), quantile(values, w, .95)]
        for suffix, value in zip(["mean", "median", "p95"], expected):
            check([row[f"{field}_{suffix}"]], [value], f"{key} {field} {suffix}")
    cert_rate = np.nan if interface == "energy_only" else part.groupby("group_id").certified_compression.all().mean()
    actual_rate = part.groupby("group_id").actual_pass_compression.all().mean()
    check([row.group_certified_compression, row.group_actual_pass_compression], [cert_rate, actual_rate], "group rates")
    for flag, denominator in [("original_joint_utility", "FULL"), ("structural48_denominator_sensitivity", "structural48"), ("ZIP_denominator_sensitivity", "ZIP")]:
        expected = cert_rate >= .5 and row[f"ratio_{denominator}_median"] <= .75
        assert bool(row[flag]) == expected

for key, part in cross.groupby(["method", "interface"]):
    a = r.loc[(r.model == "single6") & (r.method == key[0]) & (r.interface == key[1])].set_index("record_id").loc[part.record_id]
    b = r.loc[(r.model == "multilevel54") & (r.method == key[0]) & (r.interface == key[1])].set_index("record_id").loc[part.record_id]
    assert np.array_equal(a.samples, b.samples) and np.array_equal(a.duration_s, b.duration_s)
    ratio = b.measured_bytes.to_numpy() / a.measured_bytes.to_numpy()
    check(part.multi_to_single_bytes, ratio, "paired absolute cost")
    row = cs.loc[(cs.method == key[0]) & (cs.interface == key[1])].iloc[0]
    w = weights(part)
    check([row.multi_to_single_bytes_median, row.weighted_fraction_multi_bytes_smaller], [quantile(ratio, w, .5), np.dot(w, ratio < 1)], "paired summaries")

formal = s.loc[s.interface != "energy_only"]
multi = formal.loc[formal.model == "multilevel54"]
single = formal.loc[formal.model == "single6"]
pod_multi = multi.loc[(multi.method == "response_POD") & (multi.interface == "axis")].iloc[0]
pod_single = single.loc[(single.method == "response_POD") & (single.interface == "axis")].iloc[0]
pod_pair = cs.loc[(cs.method == "response_POD") & (cs.interface == "axis")].iloc[0]
findings = dict(
    analysis_status="POST_RESULT_EXPLANATORY_NO_RESELECTION",
    primary_multi_utility=int(multi.original_joint_utility.sum()),
    multi_structural48_denominator_pass=int(multi.structural48_denominator_sensitivity.sum()),
    multi_ZIP_denominator_pass=int(multi.ZIP_denominator_sensitivity.sum()),
    single_primary_utility=int(single.original_joint_utility.sum()),
    multi_POD_axis=pod_multi.to_dict(), single_POD_axis=pod_single.to_dict(),
    paired_POD_axis=pod_pair.to_dict(),
    interpretation=[
        "Relative compression is a within-target property; the 6- and 54-channel targets carry different spatial response information.",
        "Replacing the 54-channel FULL denominator by the actually serialized structural48 denominator isolates six zero-response directions without changing selected packets.",
        "Ratios of paired bytes and group-weighted medians are calculated before aggregation; no ratio of marginal medians substitutes for a paired result.",
        "The ZIP and structural48 comparisons retain their respective source-history and declared-response information scopes."
    ])
(OUT / "findings.json").write_text(json.dumps(findings, ensure_ascii=False, indent=2, allow_nan=True), encoding="utf-8")
summary = dict(status="PASS_INDEPENDENT_COST_RECOMPUTATION", checked_utc=datetime.now(timezone.utc).isoformat(),
    numeric_comparisons=compared, maximum_relative_or_absolute_error=max_rel_error,
    input_and_code_hashes_verified=len(sources), record_rows=6720, summary_rows=20, paired_record_rows=3360,
    source_manifest_sha256=sha(OUT / "input_code_sha256.csv"),
    verification_code_sha256=sha(Path(__file__)),
    output_hashes={p.name:sha(p) for p in sorted(OUT.glob("*.csv"))})
(OUT / "independent_verification.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
print(json.dumps({"verification":summary,"findings":findings}, ensure_ascii=False))
