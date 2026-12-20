from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd

out = Path(__file__).resolve().parent
project = out.parents[1]
d = pd.read_csv(out / "nine_station_record_metrics.csv")
segments = pd.read_csv(out / "segment_effective_actions.csv")
cv = pd.read_csv(out / "vertical_transport_convention_comparison.csv")
metrics = ["centered_normalized_RMS_error", "correlation", "transport_to_actual_RMS", "J3_relative_error", "J5_relative_error"]
rows = []
for (family, height, component), group in d.groupby(["family", "height_m", "component"], sort=False):
    row = {"family": family, "height_m": height, "component": component, "records": len(group)}
    for col in metrics:
        a = group[col].to_numpy()
        for q, label in [(0, "min"), (.25, "q25"), (.5, "median"), (.75, "q75"), (1, "max")]:
            row[col + "_" + label] = float(np.quantile(a, q))
    rows.append(row)
pd.DataFrame(rows).to_csv(out / "nine_station_family_summary.csv", index=False)

model = json.loads((project / "inputs/finite_element/parameters/paper_tower_baseline_1p0m.json").read_text(encoding="utf-8"))
nodes = {n["id"]: np.array(n["xyz"]) for n in model["nodes"]}
sections = {s["id"]: s for s in model["sections"]}
heights = np.array([0, 11.5, 23, 34.5, 46, 57.5, 69, 80.5, 87.5])
mass = np.zeros(8)
for e in model["elements"]:
    p, q = nodes[e["n1"]], nodes[e["n2"]]
    zl, zu = sorted([p[2], q[2]])
    sec = sections[e["section"]]
    me = sec["rho"] * sec["A"] * np.linalg.norm(p-q)
    for i, (a, b) in enumerate(zip(heights[:-1], heights[1:])):
        if zu-zl > 1e-10:
            fraction = max(0, min(zu,b)-max(zl,a))/(zu-zl)
        else:
            fraction = float(a <= zl < b)
        mass[i] += me*fraction
for pm in model["point_masses"]:
    zz = nodes[pm["node"]][2]
    for i, (a, b) in enumerate(zip(heights[:-1], heights[1:])):
        if a <= zz < b:
            mass[i] += pm["mass"]
mass_table = pd.DataFrame({"lower_height_m": heights[:-1], "upper_height_m": heights[1:], "FE_segment_mass_kg": mass,
                           "FE_gravity_Fz_N_at_g9p80665": -mass*9.80665})
mass_table.to_csv(out / "FE_segment_mass.csv", index=False)
vertical = segments[segments.component == "Fz"].merge(mass_table, on=["lower_height_m", "upper_height_m"])
vertical["mean_effective_action_to_FE_gravity_ratio"] = vertical.effective_segment_action_mean / vertical.FE_gravity_Fz_N_at_g9p80665
vertical.to_csv(out / "exploratory_gravity_consistency.csv", index=False)

base = d[d.height_m == 0]
bend = base[base.component.isin(["Mx", "My"])]
convention = cv.groupby("vertical_transport_sign").horizontal_bending_normalized_RMS_error.agg(["median", "min", "max"])
convention.to_csv(out / "vertical_convention_summary.csv")
summary = {
    "scope": "Descriptive mechanics audit of all source records; numerical calculations performed in MATLAB R2024b.",
    "independence": "Stations and channels are correlated observations of a record; no treating 18,468 rows as independent samples.",
    "records": int(d.record_id.nunique()),
    "component_rows": len(d),
    "all_numeric_metrics_finite": bool(np.isfinite(d[metrics].to_numpy()).all()),
    "base_horizontal_bending_RMS_error_median": float(bend.centered_normalized_RMS_error.median()),
    "base_horizontal_bending_abs_J3_error_median": float(bend.J3_relative_error.abs().median()),
    "base_horizontal_bending_abs_J5_error_median": float(bend.J5_relative_error.abs().median()),
    "direct_top_identity_error_max": float(d[d.height_m == 87.5].centered_normalized_RMS_error.max()),
    "base_Fz_mean_difference_over_FE_gravity_median": float((base[base.component == "Fz"].set_index("record_id").actual_mean - d[(d.height_m == 87.5) & (d.component == "Fz")].set_index("record_id").actual_mean).median() / (-mass.sum()*9.80665)),
    "FE_lower_domain_mass_kg": float(mass.sum()),
    "convention_comparison": json.loads(convention.reset_index().to_json(orient="records")),
    "python_summary_script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
}
(out / "mechanics_descriptive_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
print(json.dumps(summary, indent=2, ensure_ascii=False))
