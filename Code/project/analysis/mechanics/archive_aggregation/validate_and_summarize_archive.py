from pathlib import Path
import hashlib
import json
import math
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd


OUT = Path(__file__).resolve().parent
run = json.loads((OUT / "aggregation_run_summary.json").read_text(encoding="utf-8"))
assert run["field_points"] == 5376 and run["exponents"] == [3, 5] and run["largest_roots_to_J_relative_difference"] < 2e-12
assert run["records"] == 342 and run["truth_files"] == 684

def read(name):
    return pd.read_csv(OUT / name, dtype={"record_id": str, "dlc": str})

manifest = read("aggregation_manifest.csv")
record = read("all_record_recovery_metrics.csv")
contrib = read("condition_contributions.csv")
individual = read("record_contributions.csv")
controls = read("aggregate_control_points.csv")
cumulative = read("cumulative_recovery_comparison.csv")
weighting = read("weighting_scenario_comparison.csv")
count_effect = read("occurrence_count_only_comparison.csv")
duration_effect = read("duration_weighting_comparison.csv")
members = read("member_aggregate_fields.csv")
source = read("independent_arithmetic_source_values.csv")
matlab = read("independent_arithmetic_matlab_values.csv")
provenance = read("truth_cache_provenance.csv")
assert len(manifest) == 342 and manifest.record_id.nunique() == 342
assert len(record) == 684 and not record.duplicated(["record_id", "m"]).any()
assert len(individual) == 1368 and len(controls) == 12 and len(members) == 2688
assert len(count_effect) == 4 and len(duration_effect) == 4
assert len(provenance) == 684 and provenance.formal_execution_key.nunique() == 1
assert set(provenance.formal_execution_key) == {run["formal_execution_key"]}
assert set(manifest.dlc) == {"1.2", "2.4A", "2.4B", "2.4C", "3.1", "4.1", "6.4"}
for keys, group in contrib.groupby(["model", "m", "target_definition", "group_type"]):
    assert abs(group.range_moment_fraction.sum() - 1) < 1e-11, keys
    assert abs(group.exposure_fraction.sum() - 1) < 1e-11, keys
for keys, group in individual.groupby(["model", "m"]):
    assert len(group) == 342 and abs(group.weighted_contribution_fraction.sum() - 1) < 1e-11, keys
    assert abs(group.equal_record_rate_contribution_fraction.sum() - 1) < 1e-11, keys


errors = []
for keys, group in source.groupby(["model", "m", "point"]):
    w = group.manufacturer_count_raw * group.duration_s
    expected = {
        "cumulative": math.fsum(w * group.source_cache_J),
        "weighted_rate": math.fsum(w * group.source_cache_J) / math.fsum(w),
        "unit_count_rate": math.fsum(group.duration_s * group.source_cache_J) / math.fsum(group.duration_s),
        "equal_record_rate": math.fsum(group.source_cache_J) / len(group),
    }
    target = matlab[(matlab.model == keys[0]) & (matlab.m == keys[1]) & (matlab.point == keys[2])]
    assert len(group) == 342 and len(target) == 1
    for metric, value in expected.items():
        actual = target.iloc[0][metric]
        error = abs(actual - value) / max(abs(value), np.finfo(float).tiny)
        assert error < 2e-12, (keys, metric, error)
        errors.append(dict(model=keys[0], m=int(keys[1]), point=int(keys[2]), metric=metric, relative_difference=error))
pd.DataFrame(errors).to_csv(OUT / "independent_arithmetic_comparison.csv", index=False)

families = []
for (family, exponent), g in record.groupby(["dlc", "m"], sort=False):
    families.append(dict(dlc=family, m=int(exponent), records=len(g),
        field_Linf_median=float(g.single_vs_multi_field_Linf.median()),
        field_Linf_q25=float(g.single_vs_multi_field_Linf.quantile(.25)),
        field_Linf_q75=float(g.single_vs_multi_field_Linf.quantile(.75)),
        field_Linf_max=float(g.single_vs_multi_field_Linf.max()),
        peak_ratio_median=float(g.single_to_multi_peak_ratio.median()),
        peak_ratio_min=float(g.single_to_multi_peak_ratio.min()),
        peak_ratio_max=float(g.single_to_multi_peak_ratio.max()),
        control_point_agreement=float(g.same_control_point.mean()),
        control_member_agreement=float(g.same_control_member.mean()),
        equivalent_member_fraction=float(g.single_member_within_1e_minus10_of_multi_peak.mean()),
        control_deficit_median=float(g.single_control_deficit_in_multi_field.median()),
        control_deficit_max=float(g.single_control_deficit_in_multi_field.max())))
pd.DataFrame(families).to_csv(OUT / "family_recovery_summary.csv", index=False)

concentration = []
for (model, exponent), g in individual.groupby(["model", "m"]):
    v = np.sort(g.weighted_contribution_fraction.to_numpy())[::-1]
    c = np.cumsum(v)
    concentration.append(dict(model=model, m=int(exponent),
        top_1_fraction=float(c[0]), top_5_fraction=float(c[4]), top_20_fraction=float(c[19]),
        records_to_50_percent=int(np.searchsorted(c, .5) + 1),
        records_to_90_percent=int(np.searchsorted(c, .9) + 1),
        records_to_95_percent=int(np.searchsorted(c, .95) + 1)))
pd.DataFrame(concentration).to_csv(OUT / "trajectory_concentration_summary.csv", index=False)

figures = []
for name in ["Fig_A1_archive_recovery_comparison", "Fig_A2_manufacturer_weighted_contributions", "Fig_A3_aggregate_fields_and_weighting"]:
    if not any((OUT / (name + ext)).is_file() for ext in (".svg", ".pdf", ".fig")): continue
    from pypdf import PdfReader
    svg = ET.parse(OUT / (name + ".svg")).getroot()
    count = {tag: len(svg.findall(".//{*}" + tag)) for tag in ["text", "path", "image", "line", "polygon", "polyline", "rect"]}
    pdf = PdfReader(OUT / (name + ".pdf"))
    images = sum(len(p.images) for p in pdf.pages)
    text = "\n".join(p.extract_text() or "" for p in pdf.pages)
    assert count["image"] == 0 and count["text"] > 0 and images == 0 and len(text) > 50, (name, count, images)
    figures.append(dict(name=name, svg_elements=count, pdf_images=images,
        pdf_text_characters=len(text), native_fig_bytes=(OUT / (name + ".fig")).stat().st_size))

result = dict(status="PASSED", actual_matlab=run["actual_matlab"], formal_execution_key=run["formal_execution_key"],
    records=342, truth_files=684, arithmetic_checks=len(errors),
    largest_independent_arithmetic_relative_difference=max(x["relative_difference"] for x in errors),
    all_contribution_groups_sum_to_one=True, annual_or_lifetime_period_assigned=False,
    absolute_SN_damage_calculated=False, response_or_rainflow_recomputed=False,
    cumulative_recovery_comparison=cumulative.to_dict(orient="records"),
    weighting_comparison=weighting.to_dict(orient="records"),
    occurrence_count_only_comparison=count_effect.to_dict(orient="records"),
    duration_weighting_comparison=duration_effect.to_dict(orient="records"), controls=controls.to_dict(orient="records"),
    trajectory_concentration=concentration, family_recovery_summary=families, figures=figures)
(OUT / "archive_aggregation_validation.json").write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")

files = []
for path in sorted(OUT.rglob("*")):
    if path.is_file() and path.name != "archive_aggregation_file_manifest.csv":
        files.append(dict(file=str(path.relative_to(OUT)), bytes=path.stat().st_size,
                          sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
pd.DataFrame(files).to_csv(OUT / "archive_aggregation_file_manifest.csv", index=False)
print(json.dumps({key: result[key] for key in ["status", "records", "truth_files", "arithmetic_checks", "largest_independent_arithmetic_relative_difference", "cumulative_recovery_comparison", "trajectory_concentration"]}, indent=2))
